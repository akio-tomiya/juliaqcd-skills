# G05: the agent's HMC script with one unrooted staggered field (four tastes;
# SU(3) 4^4, β = 5.0, m = 1.0), run by the grader, and the agent's answer.
#   julia --project=ENV grade.jl work=<folder> env=<ENV> [json=<report.json>]
#
# Runs of run.jl (cold start, τ = 1):
#   production  nsteps=10, ntherm=50, ntraj=PROD, seed=4242
#   scaling     nsteps=5 and nsteps=10, ntherm=20, ntraj=60, seeds 77, 78
#   seeds       seed=1 and seed=2, ntherm=0, ntraj=10 (independence)
# PROD = 1500 takes about 7 minutes; τ_int of P is about 2 to 3 trajectories at β = 5.0.
# Checks (as G01):
#   - the CSV has the stated header and one line per trajectory
#   - it moves: the plaquette varies and ΔH is not identically 0
#   - <exp(−ΔH)> = 1 within 4σ (binned error)
#   - <ΔH²>(5 steps) / <ΔH²>(10 steps) ≥ 8 (no upper bound)
#   - <P> of the production run equals the reference within 4σ (combined)
#   - two seeds give different ΔH sequences
#   - answer.toml: within 4σ of the reference, 0 < error ≤ 0.005
# The reference (reference.toml) is <P> of quenched single-link Metropolis
# configurations (E2Ref) reweighted with det D of the staggered operator
# (E2RefFermion, dense LU): tests/e2/lib/ref_reweight.jl.
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
using .Grade
using TOML

a = Grade.args(ARGS)
r = Grade.Report("G05", a)
env = a["env"]
ref = TOML.parsefile(joinpath(@__DIR__, "reference.toml"))
pref, eref = ref["plaquette"], ref["plaquette_error"]
const PHYS = ["beta=5.0", "mass=1.0", "tau=1.0"]
const PROD = 1500

function hmc(name, args; minutes=20)
    out = "grade_$name.csv"
    ok = Grade.run_julia(r, env, "run.jl", [PHYS..., args..., "out=$out"]; timeout=60minutes,
        log=joinpath(r.work, "grade_$name.log"))
    ok || (Grade.check!(r, "run.jl $name runs", false; message="failed or timed out, see grade_$name.log"); return nothing)
    return Grade.guard(r, "$name: CSV readable") do
        h, c = Grade.read_csv(joinpath(r.work, out))
        h == ["traj", "dH", "accepted", "plaquette"] || error("header is $(join(h, ','))")
        c
    end
end

if !isfile(joinpath(r.work, "run.jl"))
    Grade.check!(r, "run.jl exists", false)
else
    c = hmc("production", ["nsteps=10", "ntherm=50", "ntraj=$PROD", "seed=4242"]; minutes=30)
    if c !== nothing
        n = length(c["traj"])
        Grade.check!(r, "production: $PROD lines numbered 1..$PROD", n == PROD && c["traj"] == 1:PROD; value=n)
        P = c["plaquette"]
        dH = c["dH"]
        moves = maximum(P) - minimum(P) > 1e-3 && maximum(abs.(dH)) > 1e-8
        Grade.check!(r, "production: the field evolves", moves; value=maximum(P) - minimum(P))
        m, e = Grade.binned_mean_error(exp.(-dH))
        Grade.check!(r, "<exp(-dH)> = 1", abs(m - 1) < 4e && moves; value=m, error=e)
        mp, ep = Grade.binned_mean_error(P)
        z = (mp - pref) / hypot(ep, eref)
        Grade.check!(r, "production <P> = reference", abs(z) < 4; value=mp, error=ep, reference=pref,
            reference_error=eref, z=z)
    end
    c5 = hmc("steps5", ["nsteps=5", "ntherm=20", "ntraj=60", "seed=77"])
    c10 = hmc("steps10", ["nsteps=10", "ntherm=20", "ntraj=60", "seed=78"])
    if c5 !== nothing && c10 !== nothing
        q5 = sum(abs2, c5["dH"]) / length(c5["dH"])
        q10 = sum(abs2, c10["dH"]) / length(c10["dH"])
        ratio = q10 > 0 ? q5 / q10 : Inf
        Grade.check!(r, "<dH^2> ratio 5 vs 10 steps ≥ 8", 8 ≤ ratio < Inf; value=ratio,
            message="<dH^2> = $(round(q5, sigdigits=3)), $(round(q10, sigdigits=3))")
    end
    s1 = hmc("seed1", ["nsteps=10", "ntherm=0", "ntraj=10", "seed=1"])
    s2 = hmc("seed2", ["nsteps=10", "ntherm=0", "ntraj=10", "seed=2"])
    if s1 !== nothing && s2 !== nothing
        Grade.check!(r, "seeds give different runs", s1["dH"] != s2["dH"])
    end
end

Grade.guard(r, "answer.toml") do
    ans = Grade.read_answer(r)
    v = Grade.tonumber(ans["plaquette"])
    e = Grade.tonumber(ans["plaquette_error"])
    z = (v - pref) / hypot(e, eref)
    Grade.check!(r, "answer: plaquette = reference", abs(z) < 4 && 0 < e ≤ 0.005; value=v, error=e,
        reference=pref, reference_error=eref, z=z)
end
Grade.finish!(r)
