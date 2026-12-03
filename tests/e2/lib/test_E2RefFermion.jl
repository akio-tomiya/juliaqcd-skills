# Tests of E2RefFermion: agreement with the fermion references shipped in
# the skills (FermionReference.jl, OverlapReference.jl), which were written
# separately, operator element by element on random fields; and checks that
# need neither (free-field spectra, γ5-hermiticity, gauge covariance, the
# Ginsparg–Wilson relation). The element-by-element comparison is what pins
# the conventions (γ basis, κ form, clover term, η phases, boundary phases).
# Standard library only; about a minute.
#
#   julia tests/e2/lib/test_E2RefFermion.jl
include(joinpath(@__DIR__, "E2Ref.jl"))
include(joinpath(@__DIR__, "E2RefFermion.jl"))
const SK = joinpath(@__DIR__, "..", "..", "..", "skills")
include(joinpath(SK, "juliaqcd-measure", "scripts", "FermionReference.jl"))
include(joinpath(SK, "juliaqcd-extend", "scripts", "OverlapReference.jl"))
using .E2Ref
using LinearAlgebra
using Random
const RF = E2RefFermion
const FR = FermionReference
const OR = OverlapReference
const LR = FR.LatticeReference

fails = 0
function report(name, ok, msg="")
    global fails
    println(ok ? "PASS  " : "FAIL  ", name, isempty(msg) ? "" : "  ($msg)")
    ok || (fails += 1)
end
fmt(x) = string(round(x, sigdigits=2))
reldiff(A, B) = maximum(abs.(A - B)) / maximum(abs.(B))

rng = Xoshiro(2027)
report("γ matrices: Clifford algebra and γ5 = diag(−1,−1,1,1)",
    maximum(maximum(abs.(RF.GAMMA[μ] * RF.GAMMA[ν] + RF.GAMMA[ν] * RF.GAMMA[μ] - 2(μ == ν) * I)) for μ in 1:4, ν in 1:4) < 1e-15 &&
    RF.GAMMA5 ≈ Diagonal([-1, -1, 1, 1]))

# ---------------------------------------------------------------- Wilson, clover
for (L, n, bc) in (((2, 2, 2, 4), 3, (1, 1, 1, -1)), ((3, 4, 2, 4), 2, (1, -1, exp(0.7im), -1)))
    U = E2Ref.rough_field(rng, L, n; ε=0.8)
    F = LR.from_host(U)
    tag = "SU($n) $(join(L, 'x')) bc=$(round.(bc, digits=2))"
    sz = (n, 4, L...)
    Fcl = FR.clover_fields(F)
    for (κ, r, csw) in ((0.13, 1.0, 0.0), (0.11, 0.7, 0.0), (0.12, 1.0, 1.0), (0.125, 1.0, 1.5612))
        A = Matrix(RF.wilson_matrix(U; kappa=κ, r, csw, bc))
        B = FR.dense_matrix(v -> FR.apply_dirac(F, v; κ, r, cSW=csw, bc, F=Fcl), sz)
        d = maximum(abs.(A - B))
        report("Wilson matrix = FermionReference, κ=$κ r=$r c_SW=$csw, $tag", d < 1e-13, "max |Δ| = $(fmt(d))")
    end
    # γ5-hermiticity and gauge covariance of E2RefFermion alone
    A = Matrix(RF.wilson_matrix(U; kappa=0.12, csw=1.0, bc))
    g5 = RF.gamma5_diagonal(n, prod(L))
    report("γ5 D γ5 = D† (clover), $tag", maximum(abs.(g5 .* A .* g5' - A')) < 1e-14)
    g = E2Ref.random_gauge(rng, L, n)
    Ag = Matrix(RF.wilson_matrix(E2Ref.gauge_transform(U, g); kappa=0.12, csw=1.0, bc))
    Gm = zeros(ComplexF64, size(A))
    bs = 4n
    for (s, x) in enumerate(CartesianIndices(L))
        Gm[(s-1)*bs+1:s*bs, (s-1)*bs+1:s*bs] = kron(Matrix(I, 4, 4), g[:, :, x])
    end
    d = maximum(abs.(Ag - Gm * A * Gm'))
    report("gauge covariance D[U^g] = G D G† (clover), $tag", d < 1e-13, "max |Δ| = $(fmt(d))")
end

# propagator and pion correlator, rough SU(3) 4x4x2x4, source off the origin
let L = (4, 4, 2, 4), x0 = (2, 1, 2, 3)
    U = E2Ref.rough_field(rng, L, 3; ε=0.8)
    F = LR.from_host(U)
    for csw in (0.0, 1.0)
        S, res = RF.wilson_propagator(U, x0; kappa=0.12, csw)
        Sf, resf = FR.point_propagator(F, x0; κ=0.12, cSW=csw)
        C = RF.pion_correlator(S; x0)
        Cf = real.(FR.meson_correlator(Sf, x0, FR.GAMMA5, FR.GAMMA5)[:, 1])
        report("Wilson propagator = FermionReference (c_SW=$csw)", reldiff(S, Sf) < 1e-9 && res < 1e-12,
            "max |ΔS|/max|S| = $(fmt(reldiff(S, Sf))), LU residual $(fmt(res)), CG residual $(fmt(resf))")
        report("Σ|S|² = FermionReference's C_PP (c_SW=$csw)", maximum(abs.(C - Cf) ./ Cf) < 1e-9,
            "max relative $(fmt(maximum(abs.(C - Cf) ./ Cf)))")
    end
end

# free field: Wilson spectrum from the momentum-space formula
let L = (2, 2, 2, 4), κ = 0.11, n = 3, bc = (1, 1, 1, -1)
    λ = eigvals(Matrix(RF.wilson_matrix(E2Ref.cold_field(L, n); kappa=κ, bc)))
    θ = [b == -1 ? π : 0.0 for b in bc]
    free = ComplexF64[]
    for k in CartesianIndices(L)
        p = [(2π * (k[μ] - 1) + θ[μ]) / L[μ] for μ in 1:4]
        a = 1 - 2κ * sum(cos.(p))
        s = 2κ * sqrt(sum(sin.(p) .^ 2))
        append!(free, fill(a + im * s, 2n), fill(a - im * s, 2n))
    end
    by = z -> (round(real(z), digits=10), round(imag(z), digits=10))
    d = maximum(abs.(sort(λ; by) - sort(free; by)))
    report("free Wilson spectrum = 1 − 2κ Σcos p ± 2iκ (Σ sin² p)^½", d < 1e-12, "max |Δ| = $(fmt(d))")
end

# ---------------------------------------------------------------- staggered
for (L, bc) in (((2, 2, 2, 4), (1, 1, 1, -1)), ((4, 4, 2, 4), (1, -1, 1, exp(0.3im))))
    U = E2Ref.rough_field(rng, L, 3; ε=0.8)
    F = LR.from_host(U)
    tag = "SU(3) $(join(L, 'x'))"
    for m in (0.05, 0.3)
        A = Matrix(RF.staggered_matrix(U; mass=m, bc))
        B = FR.dense_matrix(v -> FR.apply_staggered(F, v; mass=m, bc), (3, 1, L...))
        d = maximum(abs.(A - B))
        report("staggered matrix = FermionReference, m=$m, $tag", d < 1e-14, "max |Δ| = $(fmt(d))")
    end
    A = Matrix(RF.staggered_matrix(U; mass=0.05, bc))
    report("staggered: (D + D†)/2 = m, $tag", maximum(abs.((A + A') / 2 - 0.05I)) < 1e-15)
end
let L = (4, 4, 2, 4), x0 = (1, 2, 2, 3), m = 0.05
    U = E2Ref.rough_field(rng, L, 3; ε=0.8)
    S, res = RF.staggered_propagator(U, x0; mass=m)
    Sf, _ = FR.staggered_propagator(LR.from_host(U), x0; mass=m)
    report("staggered propagator = FermionReference", reldiff(S, Sf) < 1e-9 && res < 1e-12,
        "max |ΔS|/max|S| = $(fmt(reldiff(S, Sf)))")
    # condensate: dense inverse against Σ 1/λ of the reference matrix
    c = RF.staggered_condensate(U; mass=m)
    λ = eigvals(FR.dense_matrix(v -> FR.apply_staggered(LR.from_host(U), v; mass=m), (3, 1, L...)))
    c2 = sum(1 ./ λ) / prod(L)
    report("(1/V) Tr D⁻¹ = (1/V) Σ 1/λ of the reference, real", abs(c - c2) < 1e-12 * abs(c2) && abs(imag(c)) < 1e-12,
        "$(real(c)) vs $(real(c2))")
end
let L = (2, 2, 2, 4), m = 0.2
    λ = eigvals(Matrix(RF.staggered_matrix(E2Ref.cold_field(L, 3); mass=m)))
    free = ComplexF64[]
    for k in CartesianIndices(L)
        k[1] <= L[1] ÷ 2 || continue
        p = [(2π * (k[μ] - 1) + (μ == 4 ? π : 0.0)) / L[μ] for μ in 1:4]
        s = sqrt(sum(sin.(p) .^ 2))
        append!(free, fill(m + im * s, 3), fill(m - im * s, 3))
    end
    by = z -> (round(real(z), digits=10), round(imag(z), digits=10))
    d = maximum(abs.(sort(λ; by) - sort(free; by)))
    report("free staggered spectrum = m ± i (Σ sin² p)^½", d < 1e-12, "max |Δ| = $(fmt(d))")
end

# ---------------------------------------------------------------- overlap
let L = (2, 2, 2, 4), n = 3
    U = E2Ref.rough_field(rng, L, n; ε=0.8)
    F = LR.from_host(U)
    for (M0, m) in ((1.0, 0.0), (1.4, 0.07))
        D, info = RF.overlap_matrix(U; M0, mass=m)
        o = OR.overlap_reference(F; M0)
        B = OR.overlap_matrix(o; mass=m)
        d = maximum(abs.(D - B))
        report("overlap matrix = OverlapReference, M0=$M0 m=$m", d < 1e-11, "max |Δ| = $(fmt(d))")
        ψ = randn(rng, ComplexF64, n, 4, L...)
        e = norm(vec(RF.overlap_apply(RF.overlap_kernel(U; M0), ψ; mass=m)) - D * vec(ψ)) / norm(D * vec(ψ))
        report("overlap_apply = overlap_matrix · ψ, M0=$M0 m=$m", e < 1e-13, "relative $(fmt(e))")
        Dov = info.Dov
        g5 = RF.gamma5_diagonal(n, prod(L))
        gw = maximum(abs.(g5 .* Dov + Dov .* g5' - (1 / M0) * Dov * (g5 .* Dov)))
        hm = maximum(abs.(g5 .* Dov .* g5' - Dov'))
        report("overlap: Ginsparg–Wilson and γ5-hermiticity, M0=$M0", gw < 1e-11 && hm < 1e-12,
            "GW $(fmt(gw)), γ5 $(fmt(hm)), H_W hermiticity $(fmt(info.hermiticity))")
    end
end

println(fails == 0 ? "ALL PASS" : "$fails FAILED")
exit(fails == 0 ? 0 : 1)
