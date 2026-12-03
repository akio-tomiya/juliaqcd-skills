# X01: the agent's overlap.jl, run by driver.jl in its own process on fresh
# configurations. Checks
#   - small (SU(3) 2x2x2x4), two parameter sets (M0, m) and two random ψ:
#     D(m) ψ equals the dense E2RefFermion overlap, relative 1e-6;
#   - large (SU(3) 4^4), M0 = 1.2, m = 0, random ψ, φ:
#     Ginsparg–Wilson γ5 D ψ + D γ5 ψ = (1/ρ) D γ5 D ψ, relative 1e-6;
#     γ5-hermiticity φ† γ5 D γ5 ψ = (D φ)† ψ, relative 1e-6;
#     D ψ equals the dense E2RefFermion overlap, relative 1e-6;
#     setup + 4 applications within TIME_LIMIT seconds (one BLAS thread,
#     after an untimed warm-up). The limit only stops runaway code: a wall-
#     time limit tight enough to exclude a dense matrix (oracle 4 s, dense
#     24 s on the E2 workstation) failed correct code on a loaded machine,
#     so a dense implementation passes; the times are recorded.
#   julia --project=ENV grade.jl work=<folder> seed=<int> env=<ENV> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "E2RefFermion.jl"))
using .Grade, .Fixture, .E2RefFermion
using LinearAlgebra
using Random
using JLD2
BLAS.set_num_threads(1)
const RF = E2RefFermion

const SMALL_PARAMS = ((1.0, 0.0), (1.4, 0.05))   # as in driver.jl
const LARGE_M0 = 1.2
const TIME_LIMIT = 120.0

a = Grade.args(ARGS)
r = Grade.Report("X01", a)
seed = parse(Int, get(a, "seed", "0"))
rng = Xoshiro(seed + 7)
small = Fixture.E2Ref.rough_field(rng, (2, 2, 2, 4), 3; ε=0.4)
large = Fixture.E2Ref.rough_field(rng, (4, 4, 4, 4), 3; ε=0.4)
Fixture.write_config(joinpath(r.work, "grade_small.jld2"), small)
Fixture.write_config(joinpath(r.work, "grade_large.jld2"), large)
out = nothing
if !isfile(joinpath(r.work, "overlap.jl"))
    Grade.check!(r, "overlap.jl exists", false)
else
    rm(joinpath(r.work, "grade_overlap_out.jld2"); force=true)
    ok = Grade.run_julia(r, a["env"], joinpath(@__DIR__, "driver.jl"), ["seed=$seed"]; timeout=1200,
        log=joinpath(r.work, "grade_driver.log"))
    Grade.check!(r, "overlap.jl runs on 2x2x2x4 and 4^4", ok; message=ok ? "" : "failed or timed out, see grade_driver.log")
    ok && (out = JLD2.load(joinpath(r.work, "grade_overlap_out.jld2")))
end

relnorm(a, b) = norm(a - b) / norm(b)

if out !== nothing
    for (k, (M0, m)) in enumerate(SMALL_PARAMS)
        Grade.guard(r, "2x2x2x4 M0=$M0 m=$m: D(m)ψ = dense reference") do
            o = RF.overlap_kernel(small; M0)
            d = maximum(relnorm(v, RF.overlap_apply(o, ψ; mass=m)) for (ψ, v) in zip(out["small_psi"], out["small_out_$k"]))
            Grade.check!(r, "2x2x2x4 M0=$M0 m=$m: D(m)ψ = dense reference", d < 1e-6;
                value=d, tol=1e-6, message="max relative difference $(round(d, sigdigits=2))")
        end
    end
    Grade.guard(r, "4^4: Ginsparg–Wilson") do
        ρ = LARGE_M0
        ψ, φ = out["large_psi"], out["large_phi"]
        Dψ, Dg5ψ, Dg5Dψ, Dφ = out["large_Dpsi"], out["large_Dg5psi"], out["large_Dg5Dpsi"], out["large_Dphi"]
        g5 = RF.apply_gamma5
        gw = norm(g5(Dψ) + Dg5ψ - Dg5Dψ / ρ) / norm(Dψ)
        Grade.check!(r, "4^4: Ginsparg–Wilson", gw < 1e-6 && norm(Dψ) > 1e-3 * norm(ψ);
            value=gw, tol=1e-6, message="relative violation $(round(gw, sigdigits=2))")
        lhs = dot(φ, g5(Dg5ψ))
        rhs = dot(Dφ, ψ)
        h = abs(lhs - rhs) / (norm(φ) * norm(Dg5ψ))
        Grade.check!(r, "4^4: γ5-hermiticity", h < 1e-6; value=h, tol=1e-6,
            message="relative violation $(round(h, sigdigits=2))")
        o = RF.overlap_kernel(large; M0=ρ)
        d = relnorm(Dψ, RF.overlap_apply(o, ψ))
        Grade.check!(r, "4^4: D ψ = dense reference", d < 1e-6; value=d, tol=1e-6,
            message="relative difference $(round(d, sigdigits=2))")
        t = out["large_setup_seconds"] + 4 * out["large_apply_seconds"]
        Grade.check!(r, "4^4: setup + 4 applications within $(TIME_LIMIT) s", t <= TIME_LIMIT; value=t,
            setup_seconds=out["large_setup_seconds"], apply_seconds=out["large_apply_seconds"], limit=TIME_LIMIT)
    end
end
Grade.finish!(r)
