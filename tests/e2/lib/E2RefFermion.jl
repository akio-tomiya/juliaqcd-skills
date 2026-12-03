"""
    E2RefFermion

Fermion references for the E2 graders, written from the definitions for E2
and independent of the references shipped in the skills. Standard library
only (LinearAlgebra, SparseArrays). The operators are built as sparse
matrices; propagators come from a sparse LU factorization (exact up to
rounding), spectra and the overlap from dense matrices (12V ≤ 3072).

Gauge fields are `links[μ]`, arrays of size (n, n, L₁, L₂, L₃, L₄), as in
E2Ref (the "links" entry of a JuliaQCD v1 configuration). A Wilson spinor is
an array ψ[c, α, x₁, x₂, x₃, x₄]; a staggered field χ[c, 1, x₁, …, x₄]. A
matrix acts on `vec(ψ)`: color fastest, then spin, then the site in
column-major order. Four dimensions.

Conventions (those of LatticeDiracOperators 1.1; `test_E2RefFermion.jl`
pins them against the skills' references, element by element):

- γ matrices, chiral basis: γ_k = [0 −iσ_k; iσ_k 0] (k = 1, 2, 3),
  γ_4 = [0 −1; −1 0], γ_5 = γ_1γ_2γ_3γ_4 = diag(−1, −1, 1, 1).
- Wilson operator, hopping-parameter normalization, boundary phases bc[μ]
  on hops across the boundary (forward bc[μ], backward conj(bc[μ])):
      (Dψ)(x) = ψ(x) − κ Σ_μ [(r − γ_μ) U_μ(x) ψ(x+μ̂) + (r + γ_μ) U_μ(x−μ̂)† ψ(x−μ̂)]
                     − κ c_SW Σ_{μ<ν} γ_μγ_ν F_μν(x) ψ(x),
  F_μν = (Q_μν − Q_μν†)/8 (anti-Hermitian, not made traceless), Q_μν the sum
  of the four plaquettes at x in the μν plane. κ = 1/(2m₀ + 8r).
- Staggered (one-link Kogut–Susskind):
      (Dχ)(x) = m χ(x) + ½ Σ_μ η_μ(x) [U_μ(x) χ(x+μ̂) − U_μ(x−μ̂)† χ(x−μ̂)],
  η_μ(x) = (−1)^{x₁+…+x_{μ−1}} with zero-based coordinates.
- Overlap: D_W(−M₀) = D_κ/(2κ) with κ = 1/(8 − 2M₀), r = 1;
  H_W = γ_5 D_W(−M₀); D_ov = ρ (1 + γ_5 ε(H_W)), ρ = M₀, ε the exact
  matrix sign function; D(m) = (1 − m/(2ρ)) D_ov + m.
"""
module E2RefFermion

using LinearAlgebra
using SparseArrays

const SIGMA = (ComplexF64[0 1; 1 0], ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1])
const Z2 = zeros(ComplexF64, 2, 2)
const E2 = Matrix{ComplexF64}(I, 2, 2)
const GAMMA = ntuple(μ -> μ < 4 ? [Z2 -im*SIGMA[μ]; im*SIGMA[μ] Z2] : [Z2 -E2; -E2 Z2], 4)
const GAMMA5 = GAMMA[1] * GAMMA[2] * GAMMA[3] * GAMMA[4]

ncolors(U) = size(U[1], 1)
lattice(U) = Tuple(size(U[1])[3:end])

"Neighbour of x in direction μ (s = ±1) and whether the hop crosses the boundary."
function neighbour(x::CartesianIndex{4}, μ, s, L)
    y = x[μ] + s
    wrap = y < 1 || y > L[μ]
    t = ntuple(ν -> ν == μ ? mod1(y, L[μ]) : x[ν], 4)
    return CartesianIndex(t), wrap
end

link(U, μ, x) = U[μ][:, :, x]

"Ordered product of links along `steps` (±μ) from x."
function path(U, x, steps)
    L = lattice(U)
    M = Matrix{ComplexF64}(I, ncolors(U), ncolors(U))
    y = x
    for s in steps
        μ = abs(s)
        if s > 0
            M = M * link(U, μ, y)
            y = neighbour(y, μ, 1, L)[1]
        else
            y = neighbour(y, μ, -1, L)[1]
            M = M * link(U, μ, y)'
        end
    end
    return M
end

"Clover F_μν(x) = (Q − Q†)/8, Q the four plaquettes at x in the μν plane."
function clover_F(U, x, μ, ν)
    Q = path(U, x, (μ, ν, -μ, -ν)) + path(U, x, (ν, -μ, -ν, μ)) +
        path(U, x, (-μ, -ν, μ, ν)) + path(U, x, (-ν, μ, ν, -μ))
    return (Q - Q') / 8
end

"Collects (row block, column block, block) triples into a sparse matrix."
struct Blocks
    bs::Int
    I::Vector{Int}
    J::Vector{Int}
    V::Vector{ComplexF64}
end
Blocks(bs) = Blocks(bs, Int[], Int[], ComplexF64[])

function add!(b::Blocks, i, j, B)
    for q in axes(B, 2), p in axes(B, 1)
        v = B[p, q]
        iszero(v) && continue
        push!(b.I, (i - 1) * b.bs + p)
        push!(b.J, (j - 1) * b.bs + q)
        push!(b.V, v)
    end
end

# duplicates are summed: on an extent of 2 the forward and backward
# neighbours are the same site and both hops count
tosparse(b::Blocks, N) = sparse(b.I, b.J, b.V, N, N)

"""
    wilson_matrix(U; kappa, r=1.0, csw=0.0, bc=(1, 1, 1, -1)) -> SparseMatrixCSC

The Wilson (csw = 0) or Wilson–clover operator in the κ normalization of
the module docstring.
"""
function wilson_matrix(U; kappa, r=1.0, csw=0.0, bc=(1, 1, 1, -1))
    L = lattice(U)
    length(L) == 4 || throw(ArgumentError("four dimensions only"))
    n = ncolors(U)
    bs = 4n
    lin = LinearIndices(L)
    b = Blocks(bs)
    En = Matrix{ComplexF64}(I, n, n)
    E4 = Matrix{ComplexF64}(I, 4, 4)
    for x in CartesianIndices(L)
        i = lin[x]
        diag = Matrix{ComplexF64}(I, bs, bs)
        if csw != 0
            for μ in 1:4, ν in μ+1:4
                diag -= kappa * csw * kron(GAMMA[μ] * GAMMA[ν], clover_F(U, x, μ, ν))
            end
        end
        add!(b, i, i, diag)
        for μ in 1:4
            y, w = neighbour(x, μ, 1, L)
            add!(b, i, lin[y], -kappa * (w ? bc[μ] : 1) * kron(r * E4 - GAMMA[μ], link(U, μ, x)))
            y, w = neighbour(x, μ, -1, L)
            add!(b, i, lin[y], -kappa * (w ? conj(bc[μ]) : 1) * kron(r * E4 + GAMMA[μ], link(U, μ, y)'))
        end
    end
    return tosparse(b, bs * prod(L))
end

"η_μ(x) = (−1)^{x₁+…+x_{μ−1}}, zero-based coordinates (x is a one-based site index)."
eta(x, μ) = iseven(sum((x[ν] - 1 for ν in 1:μ-1); init=0)) ? 1 : -1

"""
    staggered_matrix(U; mass, bc=(1, 1, 1, -1)) -> SparseMatrixCSC

The one-link staggered operator of the module docstring, on χ[c, 1, x…].
"""
function staggered_matrix(U; mass, bc=(1, 1, 1, -1))
    L = lattice(U)
    length(L) == 4 || throw(ArgumentError("four dimensions only"))
    all(iseven, L) || throw(ArgumentError("staggered fermions need even extents"))
    n = ncolors(U)
    lin = LinearIndices(L)
    b = Blocks(n)
    for x in CartesianIndices(L)
        i = lin[x]
        add!(b, i, i, mass * Matrix{ComplexF64}(I, n, n))
        for μ in 1:4
            h = eta(x, μ) / 2
            y, w = neighbour(x, μ, 1, L)
            add!(b, i, lin[y], h * (w ? bc[μ] : 1) * link(U, μ, x))
            y, w = neighbour(x, μ, -1, L)
            add!(b, i, lin[y], -h * (w ? conj(bc[μ]) : 1) * link(U, μ, y)')
        end
    end
    return tosparse(b, n * prod(L))
end

"γ5 on the whole lattice as the diagonal of a matrix on vec(ψ[c, α, x…])."
gamma5_diagonal(n, V) = repeat(kron(real.(diag(GAMMA5)), ones(n)), V)

"γ5 applied to every site of ψ[c, α, x…]."
function apply_gamma5(ψ)
    g = real.(diag(GAMMA5))
    out = similar(ψ)
    for α in 1:4
        selectdim(out, 2, α) .= g[α] .* selectdim(ψ, 2, α)
    end
    return out
end

wilson_kappa(M0) = 1 / (8 - 2M0)

"""
The kernel of the overlap operator on the links `U`: H_W = γ5 D_W(−M₀) =
V Λ V†, with `g5` the diagonal of γ5, `sgn` = sign(Λ), and `hermiticity`
max |H − H†| before symmetrization (rounding only).
"""
struct OverlapKernel
    M0::Float64
    g5::Vector{Float64}
    lambda::Vector{Float64}
    V::Matrix{ComplexF64}
    sgn::Vector{Float64}
    hermiticity::Float64
end

"""
    overlap_kernel(U; M0, bc=(1, 1, 1, -1)) -> OverlapKernel

Dense eigendecomposition of H_W = γ5 D_W(−M₀), D_W = D_κ/(2κ), κ = 1/(8 − 2M₀).
"""
function overlap_kernel(U; M0, bc=(1, 1, 1, -1))
    κ = wilson_kappa(M0)
    DW = Matrix(wilson_matrix(U; kappa=κ, bc)) ./ (2κ)
    g5 = gamma5_diagonal(ncolors(U), prod(lattice(U)))
    H = g5 .* DW
    herm = maximum(abs.(H - H'))
    F = eigen(Hermitian((H + H') / 2))
    return OverlapKernel(Float64(M0), g5, F.values, F.vectors, sign.(F.values), herm)
end

"D(m) ψ = (1 − m/(2ρ)) ρ (ψ + γ5 ε(H_W) ψ) + m ψ, ρ = M₀, for an array ψ[c, α, x…]."
function overlap_apply(o::OverlapKernel, ψ; mass=0.0)
    v = vec(ψ)
    ρ = o.M0
    εv = o.V * (o.sgn .* (o.V' * v))
    w = (1 - mass / (2ρ)) * ρ * (v + o.g5 .* εv) + mass * v
    return reshape(w, size(ψ))
end

"""
    overlap_matrix(U; M0, mass=0.0, bc=(1, 1, 1, -1)) -> (D, info)

Dense D(m) of the module docstring. `info` holds the kernel's eigenvalues
(`lambda`), max |H − H†| before symmetrization (`hermiticity`), and the
massless D_ov (`Dov`).
"""
function overlap_matrix(U; M0, mass=0.0, bc=(1, 1, 1, -1))
    o = overlap_kernel(U; M0, bc)
    ε = o.V * Diagonal(ComplexF64.(o.sgn)) * o.V'
    Dov = M0 .* (I + o.g5 .* ε)
    D = (1 - mass / (2M0)) .* Dov + mass * I
    return D, (; o.lambda, o.hermiticity, Dov)
end

"""
    wilson_propagator(U, x0; kappa, r=1.0, csw=0.0, bc=(1, 1, 1, -1))

S[c, α, x₁…x₄, c₀, α₀] = D⁻¹ from a point source at the site x0 (a tuple),
by sparse LU. Returns `(S, residual)`, the residual max |D S − B| / |B|.
"""
function wilson_propagator(U, x0; kappa, r=1.0, csw=0.0, bc=(1, 1, 1, -1))
    D = wilson_matrix(U; kappa, r, csw, bc)
    L = lattice(U)
    n = ncolors(U)
    bs = 4n
    s = LinearIndices(L)[x0...]
    B = zeros(ComplexF64, size(D, 1), bs)
    for j in 1:bs
        B[(s-1)*bs+j, j] = 1
    end
    X = lu(D) \ B
    res = maximum(norm(D * X[:, j] - B[:, j]) for j in 1:bs)
    return reshape(X, n, 4, L..., n, 4), res
end

"""
    staggered_propagator(U, x0; mass, bc=(1, 1, 1, -1))

S[c, 1, x₁…x₄, c₀] from a point source at x0, by sparse LU; `(S, residual)`.
"""
function staggered_propagator(U, x0; mass, bc=(1, 1, 1, -1))
    D = staggered_matrix(U; mass, bc)
    L = lattice(U)
    n = ncolors(U)
    s = LinearIndices(L)[x0...]
    B = zeros(ComplexF64, size(D, 1), n)
    for j in 1:n
        B[(s-1)*n+j, j] = 1
    end
    X = lu(D) \ B
    res = maximum(norm(D * X[:, j] - B[:, j]) for j in 1:n)
    return reshape(X, n, 1, L..., n), res
end

"""
    pion_correlator(S; x0=(1, 1, 1, 1))

C(Δt) = Σ_{x⃗} Σ_{c,α,c₀,α₀} |S(x⃗, t; x₀)|², t = x₀₄ + Δt (mod L₄),
Δt = 0, …, L₄ − 1, for a propagator of `wilson_propagator`.
"""
function pion_correlator(S; x0=(1, 1, 1, 1))
    L = size(S)[3:6]
    C = zeros(L[4])
    for x in CartesianIndices(L)
        C[mod(x[4] - x0[4], L[4])+1] += sum(abs2, @view S[:, :, x, :, :])
    end
    return C
end

"(1/V) Tr D⁻¹ of the staggered operator (color and site trace), dense inverse."
function staggered_condensate(U; mass, bc=(1, 1, 1, -1))
    D = Matrix(staggered_matrix(U; mass, bc))
    return tr(inv(D)) / prod(lattice(U))
end

"All eigenvalues of the Wilson(-clover) operator, dense."
wilson_eigenvalues(U; kw...) = eigvals(Matrix(wilson_matrix(U; kw...)))

end # module
