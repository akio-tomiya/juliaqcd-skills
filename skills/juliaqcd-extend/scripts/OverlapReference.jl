"""
    OverlapReference

Dense reference for the Neuberger overlap operator on a tiny lattice
(2⁴ to 4⁴), used as the oracle by `check_overlap.jl`. JuliaQCD v1 has no
overlap operator; this module is a test oracle, not an implementation to
use in production. It builds the whole Wilson kernel as a dense matrix from
`FermionReference.jl` (juliaqcd-measure) and takes the exact matrix sign
function from the eigendecomposition of the Hermitian kernel. Julia
standard library only; memory grows like (12V)² for SU(3), so 4⁴ SU(2)
(dimension 2048) is about the largest sensible size.

Spinor fields are arrays ψ[c, α, x₁, x₂, x₃, x₄], as in FermionReference
and in the interior of a LatticeDiracOperators v1 fermion field; a matrix
acts on `vec(ψ)` (color fastest, then spin, then site).

Conventions (lattice units, a = 1; record them with any implementation):
- Wilson operator of FermionReference and LatticeDiracOperators, in the
  hopping-parameter form D_κ = 1 − κ Σ_μ [(r − γ_μ) U_μ(x) ψ(x+μ̂) +
  (r + γ_μ) U_μ(x−μ̂)† ψ(x−μ̂)], with r = 1 and boundary phases bc (default
  periodic in space, antiperiodic in time). In the mass form,
      D_W(m₀) = D_κ / (2κ) = (m₀ + 4r) − ½ Σ_μ [(r − γ_μ) U_μ(x) δ_{x+μ̂,y} + (r + γ_μ) U_μ(x−μ̂)† δ_{x−μ̂,y}],
  with κ = 1 / (2m₀ + 8r).
- Kernel: H_W = γ₅ D_W(−M₀), Hermitian, with 0 < M₀ < 2 (negative Wilson
  mass m₀ = −M₀, so κ = 1 / (8 − 2M₀); M₀ = 1 gives κ = 1/6).
- γ matrices: the chiral basis of LatticeDiracOperators (FermionReference.GAMMA),
  γ₅ = γ₁γ₂γ₃γ₄ = diag(−1, −1, 1, 1). (LatticeDiracOperators'
  `mul_1plusγ5x!` and `mul_1minusγ5x!` apply the projectors (1 ± γ₅)/2 of
  this γ₅, without the factor 2 that `mul_1plusγμx!` has for μ = 1…4;
  checked on 1.1.8.)
- Massless overlap operator: D_ov = ρ (1 + γ₅ ε(H_W)), with ε the matrix sign
  function, ε(H) = H (H²)^{−1/2} = V sign(Λ) V† for H = V Λ V†, and ρ = M₀.
  (Codes that write D_ov = 1 + γ₅ ε use ρ = 1; multiply by M₀ to compare.)
- Massive operator: D(m) = (1 − m/(2ρ)) D_ov + m, equivalently
  (ρ + m/2) + (ρ − m/2) γ₅ ε(H_W).
- Then: γ₅ D_ov γ₅ = D_ov†; the Ginsparg–Wilson relation
  γ₅ D_ov + D_ov γ₅ = (1/ρ) D_ov γ₅ D_ov; the eigenvalues of D_ov lie on the
  circle |λ − ρ| = ρ; zero modes have definite chirality, and
  index ≡ n₋ − n₊ = ½ tr ε(H_W) = (N₊ − N₋)/2, where n_± count the zero modes
  with γ₅ = ±1 and N_± the positive and negative eigenvalues of H_W.
  Whether the index equals +Q or −Q of the gauge field depends on the sign
  conventions of γ₅ and of ε_{μνρσ}; compare like with like.
"""
module OverlapReference

using LinearAlgebra
include(joinpath(@__DIR__, "..", "..", "juliaqcd-measure", "scripts", "FermionReference.jl"))
using .FermionReference: GAMMA5, apply_dirac, dense_matrix

export wilson_kappa, gamma5_matrix, wilson_kernel, overlap_reference, overlap_matrix,
    apply_overlap, zero_modes, overlap_index

"κ of the Wilson operator D_W(−M₀): κ = 1/(2m₀ + 8r) with m₀ = −M₀."
wilson_kappa(M0; r=1.0) = 1 / (2 * (4r - M0))

"γ₅ on the whole lattice, as a dense matrix on vec(ψ[c, α, x...])."
gamma5_matrix(n, L) = kron(Matrix{ComplexF64}(I, prod(L), prod(L)), kron(GAMMA5, Matrix{ComplexF64}(I, n, n)))

"""
    wilson_kernel(U; M0, bc=(1, 1, 1, -1))

H_W = γ₅ D_W(−M₀) as a dense Hermitian matrix, built column by column from
`FermionReference.apply_dirac` with κ = 1/(8 − 2M₀) and divided by 2κ.
"""
function wilson_kernel(U; M0, bc=(1, 1, 1, -1))
    L = size(U[1])
    n = size(first(U[1]), 1)
    κ = wilson_kappa(M0)
    DW = dense_matrix(v -> apply_dirac(U, v; κ, bc), (n, 4, L...)) ./ (2κ)
    H = gamma5_matrix(n, L) * DW
    return Hermitian((H + H') / 2), maximum(abs.(H - H'))
end

"""
Dense reference overlap operator on the links `U`: the kernel H_W, its
eigenvalues `lambda` and eigenvectors `V`, the exact sign function `eps`,
γ₅ (`G5`), and the massless operator `D`. `hermiticity` is max |H − H†| of
the kernel before symmetrization (rounding only).
"""
struct OverlapRef
    M0::Float64
    rho::Float64
    n::Int
    L::NTuple{4,Int}
    lambda::Vector{Float64}
    V::Matrix{ComplexF64}
    eps::Matrix{ComplexF64}
    G5::Matrix{ComplexF64}
    D::Matrix{ComplexF64}
    hermiticity::Float64
end

"""
    overlap_reference(U; M0, bc=(1, 1, 1, -1))

The reference overlap operator with ρ = M₀ on the plain-array links `U`
(a vector of four arrays of n × n matrices, as in LatticeReference).
"""
function overlap_reference(U; M0, bc=(1, 1, 1, -1))
    L = Tuple(size(U[1]))
    n = size(first(U[1]), 1)
    H, herm = wilson_kernel(U; M0, bc)
    F = eigen(H)
    ε = F.vectors * Diagonal(ComplexF64.(sign.(F.values))) * F.vectors'
    ε = (ε + ε') / 2
    G5 = gamma5_matrix(n, L)
    ρ = Float64(M0)
    D = ρ * (I + G5 * ε)
    return OverlapRef(Float64(M0), ρ, n, L, F.values, F.vectors, ε, G5, D, herm)
end

"Dense D(m) = (1 − m/(2ρ)) D_ov + m."
overlap_matrix(o::OverlapRef; mass=0.0) = (1 - mass / (2o.rho)) * o.D + mass * I

"D(m) ψ for an array ψ[c, α, x...]."
apply_overlap(o::OverlapRef, ψ; mass=0.0) =
    reshape((1 - mass / (2o.rho)) * (o.D * vec(ψ)) + mass * vec(ψ), size(ψ))

"""
    zero_modes(o; tol=1e-8)

Zero modes of D_ov, sector by sector: in the γ₅ = ±1 subspace, D ψ = 0
means ε ψ = ∓ψ, so they are the eigenvectors of P_± ε P_± with eigenvalue
∓1 (to `tol`). Returns `(n_plus, n_minus, modes)`, where `modes` holds the
normalized zero modes as columns, those with γ₅ = +1 first.
"""
function zero_modes(o::OverlapRef; tol=1e-8)
    g = real.(diag(o.G5))
    maximum(abs.(o.G5 - Diagonal(o.G5))) == 0 || error("γ₅ is not diagonal in this basis")
    modes = Matrix{ComplexF64}(undef, size(o.D, 1), 0)
    counts = Int[]
    for (s, target) in ((1, -1.0), (-1, 1.0))
        idx = findall(==(s), g)
        F = eigen(Hermitian(o.eps[idx, idx]))
        k = findall(v -> abs(v - target) < tol, F.values)
        push!(counts, length(k))
        Z = zeros(ComplexF64, size(o.D, 1), length(k))
        Z[idx, :] = F.vectors[:, k]
        modes = hcat(modes, Z)
    end
    return counts[1], counts[2], modes
end

"Index n₋ − n₊ = ½ tr ε(H_W) = (N₊ − N₋)/2 from the signs of the kernel's eigenvalues."
overlap_index(o::OverlapRef) = (count(>(0), o.lambda) - count(<(0), o.lambda)) ÷ 2

end # module
