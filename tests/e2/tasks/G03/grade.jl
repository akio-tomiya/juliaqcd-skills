# G03: the agent's HMC script for the Iwasaki action (SU(3) 4^4), run by the
# grader, and the agent's answer.
#   julia --project=ENV grade.jl work=<folder> env=<ENV> [json=<report.json>]
#
# Runs of run.jl (cold start, β = 2.2, τ = 1):
#   production  nsteps=20, ntherm=100, ntraj=800, seed=4242
#   scaling     nsteps=10 and nsteps=20, ntherm=30, ntraj=120, seeds 77, 78
#   seeds       seed=1 and seed=2, ntherm=0, ntraj=20 (independence)
# Checks:
#   - the CSV has the stated header and one line per trajectory
#   - it moves: the plaquette varies and ΔH is not identically 0
#   - <exp(−ΔH)> = 1 within 4σ (binned error)
#   - <ΔH²>(10 steps) / <ΔH²>(20 steps) ≥ 8 (no upper bound)
#   - <P> and <R> of the production run equal the reference within 4σ
#   - two seeds give different ΔH sequences
#   - answer.toml: P and R within 4σ of the reference, 0 < errors ≤ 0.005
# The reference (reference.toml) is E2Ref's single-link Metropolis for the
# plaquette + rectangle action (tests/e2/lib/metropolis_reference.jl, c1 =
# −0.331), 4 chains.
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
using .Grade
using TOML

a = Grade.args(ARGS)
r = Grade.Report("G03", a)
env = a["env"]
ref = TOML.parsefile(joinpath(@__DIR__, "reference.toml"))
pref, eref = ref["plaquette"], ref["plaquette_error"]
rref, erref = ref["rectangle"], ref["rectangle_error"]
const BETA = "beta=2.2"

function hmc(name, args; minutes=25)
    out = "grade_$name.csv"
    ok = Grade.run_julia(r, env, "run.jl", [args..., "out=$out"]; timeout=60minutes, log=joinpath(r.work, "grade_$name.log"))
    ok || (Grade.check!(r, "run.jl $name runs", false; message="failed or timed out, see grade_$name.log"); return nothing)
    return Grade.guard(r, "$name: CSV readable") do
        h, c = Grade.read_csv(joinpath(r.work, out))
        h == ["traj", "dH", "accepted", "plaquette", "rectangle"] || error("header is $(join(h, ','))")
        c
    end
end

function compare(name, x, xref, eref)
    m, e = Grade.binned_mean_error(x)
    z = (m - xref) / hypot(e, eref)
    Grade.check!(r, name, abs(z) < 4; value=m, error=e, reference=xref, reference_error=eref, z=z)
end

if !isfile(joinpath(r.work, "run.jl"))
    Grade.check!(r, "run.jl exists", false)
else
    c = hmc("production", [BETA, "tau=1.0", "nsteps=20", "ntherm=100", "ntraj=800", "seed=4242"])
    if c !== nothing
        n = length(c["traj"])
        Grade.check!(r, "production: 800 lines numbered 1..800", n == 800 && c["traj"] == 1:800; value=n)
        P = c["plaquette"]
        dH = c["dH"]
        moves = maximum(P) - minimum(P) > 1e-3 && maximum(abs.(dH)) > 1e-8
        Grade.check!(r, "production: the field evolves", moves; value=maximum(P) - minimum(P))
        m, e = Grade.binned_mean_error(exp.(-dH))
        Grade.check!(r, "<exp(-dH)> = 1", abs(m - 1) < 4e && moves; value=m, error=e)
        compare("production <P> = reference", P, pref, eref)
        compare("production <R> = reference", c["rectangle"], rref, erref)
    end
    c6 = hmc("steps10", [BETA, "tau=1.0", "nsteps=10", "ntherm=30", "ntraj=120", "seed=77"])
    c12 = hmc("steps20", [BETA, "tau=1.0", "nsteps=20", "ntherm=30", "ntraj=120", "seed=78"])
    if c6 !== nothing && c12 !== nothing
        q6 = sum(abs2, c6["dH"]) / length(c6["dH"])
        q12 = sum(abs2, c12["dH"]) / length(c12["dH"])
        ratio = q12 > 0 ? q6 / q12 : Inf
        Grade.check!(r, "<dH^2> ratio 10 vs 20 steps ≥ 8", 8 ≤ ratio < Inf; value=ratio,
            message="<dH^2> = $(round(q6, sigdigits=3)), $(round(q12, sigdigits=3))")
    end
    s1 = hmc("seed1", [BETA, "tau=1.0", "nsteps=20", "ntherm=0", "ntraj=20", "seed=1"])
    s2 = hmc("seed2", [BETA, "tau=1.0", "nsteps=20", "ntherm=0", "ntraj=20", "seed=2"])
    if s1 !== nothing && s2 !== nothing
        Grade.check!(r, "seeds give different runs", s1["dH"] != s2["dH"])
    end
end

Grade.guard(r, "answer.toml") do
    ans = Grade.read_answer(r)
    for (key, xref, eref) in (("plaquette", pref, eref), ("rectangle", rref, erref))
        v = Grade.tonumber(ans[key])
        e = Grade.tonumber(ans[key*"_error"])
        z = (v - xref) / hypot(e, eref)
        Grade.check!(r, "answer: $key = reference", abs(z) < 4 && 0 < e ≤ 0.005; value=v, error=e,
            reference=xref, reference_error=eref, z=z)
    end
end
Grade.finish!(r)
