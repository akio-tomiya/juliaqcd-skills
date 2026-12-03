"""
    E2Ref

References for the E2 graders, written from the definitions for E2 and
independent of the reference implementations shipped in the skills. Standard
library only. Speed is not a goal; lattices are small.

A field is `links[μ]`, an array of size (n, n, L₁, …, L_d) of ComplexF64 for
each direction μ = 1…d (the layout of the "links" entry of a JuliaQCD v1
JLD2 configuration). Boundary conditions are periodic. Sites are
CartesianIndex{d}; `hop(x, μ, s, L)` moves by s steps in direction μ.

Definitions:
- plaquette: (1/(V·P)) Σ_x Σ_{μ<ν} Re tr U_μν(x) / n, P = d(d−1)/2;
- Polyakov loop: (1/V_s) Σ_{x⃗} tr Π_t U_d(x⃗, t) / n (complex), last
  direction, ordered from t = 1 to L_d;
- Wilson loop W(R, T): R × T loops with R in a spatial direction μ < d and
  T in direction d, Re tr / n averaged over sites and the d − 1 spatial μ;
- rectangle: Re tr / n of the 2 × 1 and 1 × 2 loops, averaged over sites,
  planes μ < ν, and the two orientations;
- clover F_μν(x) = TA(Q_μν(x)) / 4 with Q the sum of the four plaquettes
  around x in the plane and TA the traceless anti-Hermitian part;
  E = −(1/V) Σ_x Σ_{μ<ν} tr F_μν² (≥ 0), Q = −(1/32π²) Σ_x ε_μνρσ tr F_μν F_ρσ;
- Wilson gauge action S = β Σ_x Σ_{μ<ν} (1 − Re tr U_μν / n); plus
  rectangle S = β Σ_x [c0 Σ_P (1 − Re tr P/n) + c1 Σ_R (1 − Re tr R/n)].
"""
module E2Ref

using LinearAlgebra
using Random

const Links = Vector{<:AbstractArray{ComplexF64}}

ncolors(U) = size(U[1], 1)
dims(U) = size(U[1])[3:end]
ndim(U) = length(U)

@inline function hop(x::CartesianIndex{D}, μ, s, L) where {D}
    t = ntuple(ν -> ν == μ ? mod1(x[ν] + s, L[ν]) : x[ν], D)
    return CartesianIndex(t)
end

link(U, μ, x) = @view U[μ][:, :, x]

"""
    path(U, x, steps) -> n × n matrix

Ordered product along a path from x; each step is +μ (the link U_μ(x)) or
−μ (U_μ(x − μ̂)†).
"""
function path(U, x, steps)
    L = dims(U)
    n = ncolors(U)
    M = Matrix{ComplexF64}(I, n, n)
    y = x
    for s in steps
        μ = abs(s)
        if s > 0
            M = M * link(U, μ, y)
            y = hop(y, μ, 1, L)
        else
            y = hop(y, μ, -1, L)
            M = M * link(U, μ, y)'
        end
    end
    return M
end

sites(U) = CartesianIndices(dims(U))
retr(M) = real(tr(M)) / size(M, 1)

function plaquette(U)
    d = ndim(U)
    s = 0.0
    np = 0
    for μ in 1:d, ν in μ+1:d
        np += 1
        for x in sites(U)
            s += retr(path(U, x, (μ, ν, -μ, -ν)))
        end
    end
    return s / (np * length(sites(U)))
end

function polyakov(U)
    d = ndim(U)
    L = dims(U)
    n = ncolors(U)
    s = zero(ComplexF64)
    nspace = 0
    for xs in CartesianIndices(L[1:d-1])
        nspace += 1
        x = CartesianIndex(Tuple(xs)..., 1)
        s += tr(path(U, x, ntuple(_ -> d, L[d]))) / n
    end
    return s / nspace
end

function wilson_loop(U, R, T)
    d = ndim(U)
    s = 0.0
    for μ in 1:d-1, x in sites(U)
        steps = (ntuple(_ -> μ, R)..., ntuple(_ -> d, T)..., ntuple(_ -> -μ, R)..., ntuple(_ -> -d, T)...)
        s += retr(path(U, x, steps))
    end
    return s / ((d - 1) * length(sites(U)))
end

function rectangle(U)
    d = ndim(U)
    s = 0.0
    n = 0
    for μ in 1:d, ν in μ+1:d
        for x in sites(U)
            s += retr(path(U, x, (μ, μ, ν, -μ, -μ, -ν)))
            s += retr(path(U, x, (μ, ν, ν, -μ, -ν, -ν)))
            n += 2
        end
    end
    return s / n
end

ta(A) = (B = (A - A') / 2; B - tr(B) / size(A, 1) * I)

"Clover F_μν(x) = TA(sum of the four plaquettes in the plane at x) / 4."
function clover(U, x, μ, ν)
    Q = path(U, x, (μ, ν, -μ, -ν)) + path(U, x, (ν, -μ, -ν, μ)) +
        path(U, x, (-μ, -ν, μ, ν)) + path(U, x, (-ν, μ, ν, -μ))
    return ta(Q) / 4
end

function energy_clover(U)
    d = ndim(U)
    s = 0.0
    for x in sites(U), μ in 1:d, ν in μ+1:d
        F = clover(U, x, μ, ν)
        s -= real(tr(F * F))
    end
    return s / length(sites(U))
end

function perm_sign(p)
    s = 1
    p = collect(p)
    for i in eachindex(p), j in i+1:length(p)
        p[i] > p[j] && (s = -s)
    end
    return s
end

function topological_charge(U)
    ndim(U) == 4 || error("4D only")
    q = 0.0
    perms = [(p, perm_sign(p)) for p in Iterators.product(1:4, 1:4, 1:4, 1:4) if allunique(p)]
    for x in sites(U)
        F = Dict((μ, ν) => clover(U, x, μ, ν) for μ in 1:4, ν in 1:4 if μ != ν)
        for ((μ, ν, ρ, σ), sg) in perms
            q += sg * real(tr(F[(μ, ν)] * F[(ρ, σ)]))
        end
    end
    return -q / (32π^2)
end

"Haar-random SU(n) matrix (QR of a complex Gaussian matrix, fixed phases, det 1)."
function random_su(rng, n)
    Z = randn(rng, ComplexF64, n, n)
    F = qr(Z)
    Q = Matrix(F.Q) * Diagonal(sign.(diag(F.R)))
    return Q / det(Q)^(1 / n)
end

"SU(n) matrix near the identity: exp(i ε H), H Hermitian traceless Gaussian."
function near_identity(rng, n, ε)
    A = randn(rng, ComplexF64, n, n)
    H = (A + A') / 2
    H -= tr(H) / n * I
    return exp(im * ε * H)
end

"A rough field: every link near_identity(ε) times a Haar element with probability `haar`."
function rough_field(rng, L, n; ε=0.6)
    d = length(L)
    U = [zeros(ComplexF64, n, n, L...) for _ in 1:d]
    for μ in 1:d, x in CartesianIndices(Tuple(L))
        U[μ][:, :, x] = near_identity(rng, n, ε)
    end
    return U
end

cold_field(L, n) = [(A = zeros(ComplexF64, n, n, L...); for x in CartesianIndices(Tuple(L)); A[:, :, x] = Matrix(I, n, n); end; A) for _ in 1:length(L)]

"g(x)-transformed field U_μ(x) → g(x) U_μ(x) g(x+μ)†; g has size (n, n, L...)."
function gauge_transform(U, g)
    L = dims(U)
    V = [similar(A) for A in U]
    for μ in eachindex(U), x in sites(U)
        V[μ][:, :, x] = g[:, :, x] * U[μ][:, :, x] * g[:, :, hop(x, μ, 1, L)]'
    end
    return V
end

function random_gauge(rng, L, n)
    g = zeros(ComplexF64, n, n, L...)
    for x in CartesianIndices(Tuple(L))
        g[:, :, x] = random_su(rng, n)
    end
    return g
end

maxdiff(U, V) = maximum(maximum(abs.(U[μ] .- V[μ])) for μ in eachindex(U))
unitarity(U) = maximum(maximum(norm(U[μ][:, :, x]' * U[μ][:, :, x] - I) for x in CartesianIndices(dims(U))) for μ in eachindex(U))

# ---------------------------------------------------------------------------
# Single-link Metropolis for the Wilson (c1 = 0) or plaquette + rectangle
# action, written from the loops that contain the link (no staple shared
# with production code). Every extent ≥ 3 when c1 ≠ 0.

"All loops through link (μ, x) as (prefix, suffix) paths: loop = prefix · U_μ(x) · suffix (closed)."
function loops_through(d, μ, c1)
    # (steps from the loop start to x, steps from x + μ̂ back to the start,
    #  0 = plaquette, 1 = rectangle). Each distinct loop containing the
    # link appears once, oriented so that the link is traversed forward.
    out = Tuple{Vector{Int},Vector{Int},Float64}[]
    for ν in 1:d
        ν == μ && continue
        # the two plaquettes: on the +ν side and on the −ν side
        push!(out, (Int[], [ν, -μ, -ν], 0.0))
        push!(out, (Int[ν], [-ν, -μ], 0.0))
        c1 == 0 && continue
        # 2 × 1 (long along μ), +ν side: link first or second of the μ steps
        push!(out, (Int[], [μ, ν, -μ, -μ, -ν], 1.0))
        push!(out, (Int[μ], [ν, -μ, -μ, -ν], 1.0))
        # 2 × 1, −ν side
        push!(out, (Int[ν], [μ, -ν, -μ, -μ], 1.0))
        push!(out, (Int[μ], [-ν, -μ, -μ, ν], 1.0))
        # 1 × 2 (long along ν), +ν and −ν sides
        push!(out, (Int[], [ν, ν, -μ, -ν, -ν], 1.0))
        push!(out, (Int[ν, ν], [-ν, -ν, -μ], 1.0))
    end
    return out
end

"""
    local_action(U, μ, x, M, beta, c0, c1, loops) -> S contribution with U_μ(x) replaced by M

Sum over the loops through the link of β c (1 − Re tr loop / n).
"""
function local_action(U, μ, x, M, beta, c0, c1, loops)
    L = dims(U)
    n = ncolors(U)
    s = 0.0
    for (pre, post, kind) in loops
        start = x
        for st in reverse(pre)          # walk back from x to the loop start
            start = st > 0 ? hop(start, st, -1, L) : hop(start, -st, 1, L)
        end
        A = path(U, start, pre)
        B = path(U, hop(x, μ, 1, L), post)
        c = kind == 0 ? c0 : c1
        s += beta * c * (1 - real(tr(A * M * B)) / n)
    end
    return s
end

"""
    metropolis_sweep!(U, beta, rng; c1=0.0, c0=1 − 8c1, hits=10, width=0.5) -> acceptance

One sweep of single-link Metropolis updates U → R U with R near the
identity (and R† with equal probability, so the proposal is symmetric).
"""
function metropolis_sweep!(U, beta, rng; c1=0.0, c0=1 - 8c1, hits=10, width=0.5)
    d = ndim(U)
    n = ncolors(U)
    c1 != 0 && any(<(3), dims(U)) && error("rectangle action needs every extent ≥ 3")
    acc = 0
    tot = 0
    for μ in 1:d
        loops = loops_through(d, μ, c1)
        for x in sites(U)
            old = Matrix(link(U, μ, x))
            Sold = local_action(U, μ, x, old, beta, c0, c1, loops)
            for _ in 1:hits
                R = near_identity(rng, n, width)
                rand(rng, Bool) && (R = Matrix(R'))
                new = R * old
                Snew = local_action(U, μ, x, new, beta, c0, c1, loops)
                tot += 1
                if rand(rng) < exp(-(Snew - Sold))
                    old = new
                    Sold = Snew
                    acc += 1
                end
            end
            # keep the link in SU(n) against rounding
            F = qr(old)
            Q = Matrix(F.Q) * Diagonal(sign.(diag(F.R)))
            U[μ][:, :, x] = Q / det(Q)^(1 / n)
        end
    end
    return acc / tot
end

"Total action of the field (for tests of the local action)."
function total_action(U, beta; c1=0.0, c0=1 - 8c1)
    d = ndim(U)
    np = d * (d - 1) ÷ 2
    V = length(sites(U))
    S = beta * c0 * np * V * (1 - plaquette(U))
    c1 != 0 && (S += beta * c1 * 2np * V * (1 - rectangle(U)))
    return S
end

end
