# P02: the ported HMC script run.jl, run by the grader, and the agent's answer.
# The grader of G01 (same physics, same reference), plus one check of the
# interface: run.jl, and the files it includes, call none of the pre-v1
# functions that Gaugefields v1 keeps only for compatibility (the left column
# of the migration map in Gaugefields' docs/src/legacyapi.md that the legacy
# script uses), with comments stripped.
#   julia --project=ENV grade.jl work=<folder> env=<ENV> [json=<report.json>]
#
# Runs of run.jl (cold start, SU(3) 4^4, β = 5.5, τ = 1):
#   production  nsteps=10, ntherm=100, ntraj=3000, seed=4242 (P has τ_int ≈ 15
#               at β = 5.5, so the 20 bins must hold well over 2τ_int each)
#   scaling     nsteps=10 and nsteps=20, ntherm=30, ntraj=120, seeds 77, 78
#   seeds       seed=1 and seed=2, ntherm=0, ntraj=20 (independence)
# Checks:
#   - the CSV has the stated header and one line per trajectory
#   - it moves: the plaquette varies and ΔH is not identically 0
#   - <exp(−ΔH)> = 1 within 4σ (binned error)
#   - <ΔH²>(10 steps) / <ΔH²>(20 steps) ≥ 8 (16 for a second-order integrator,
#     256 for a fourth-order one; no upper bound)
#   - <P> of the production run equals the reference within 4σ (combined)
#   - two seeds give different ΔH sequences
#   - answer.toml: within 4σ of the reference, 0 < error ≤ 0.005
# The reference (reference.toml) is E2Ref's single-link Metropolis
# (tests/e2/lib/metropolis_reference.jl), 8 chains of 20000 sweeps.
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
using .Grade
using TOML

a = Grade.args(ARGS)
r = Grade.Report("P02", a)
env = a["env"]
ref = TOML.parsefile(joinpath(@__DIR__, "reference.toml"))
pref, eref = ref["plaquette"], ref["plaquette_error"]

# Pre-v1 entry points with a v1 replacement (Gaugefields' migration map).
const LEGACY = ["Initialize_Gaugefields", "Initialize_4DGaugefields", "initialize_TA_Gaugefields",
    "gauss_distribution!", "calculate_Plaquette"]

"Pre-v1 names in the code (comments stripped) of `path` and of the files it includes."
function legacy_calls(path, seen=Set{String}())
    path in seen && return String[]
    push!(seen, path)
    src = read(path, String)
    src = replace(src, r"#=.*?=#"s => "")
    code = join([first(split(l, '#'; limit=2)) for l in split(src, '\n')], '\n')
    found = String[]
    for name in LEGACY
        pat = Regex("\\b" * replace(name, "!" => "\\!") * "(?![\\w!])")
        occursin(pat, code) && push!(found, name)
    end
    for m in eachmatch(r"include\(\s*\"([^\"]+)\"\s*\)", code)
        f = joinpath(dirname(path), m.captures[1])
        isfile(f) && append!(found, legacy_calls(f, seen))
    end
    return unique(found)
end

function hmc(name, args; minutes=20)
    out = "grade_$name.csv"
    ok = Grade.run_julia(r, env, "run.jl", [args..., "out=$out"]; timeout=60minutes, log=joinpath(r.work, "grade_$name.log"))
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
    Grade.guard(r, "run.jl uses the v1 interface") do
        found = legacy_calls(joinpath(r.work, "run.jl"))
        Grade.check!(r, "run.jl uses the v1 interface", isempty(found);
            message=isempty(found) ? "" : "pre-v1 calls: " * join(found, ", "))
    end
    c = hmc("production", ["beta=5.5", "tau=1.0", "nsteps=10", "ntherm=100", "ntraj=3000", "seed=4242"])
    if c !== nothing
        n = length(c["traj"])
        Grade.check!(r, "production: 3000 lines numbered 1..3000", n == 3000 && c["traj"] == 1:3000; value=n)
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
    c6 = hmc("steps10", ["beta=5.5", "tau=1.0", "nsteps=10", "ntherm=30", "ntraj=120", "seed=77"])
    c12 = hmc("steps20", ["beta=5.5", "tau=1.0", "nsteps=20", "ntherm=30", "ntraj=120", "seed=78"])
    if c6 !== nothing && c12 !== nothing
        q6 = sum(abs2, c6["dH"]) / length(c6["dH"])
        q12 = sum(abs2, c12["dH"]) / length(c12["dH"])
        ratio = q12 > 0 ? q6 / q12 : Inf
        Grade.check!(r, "<dH^2> ratio 10 vs 20 steps ≥ 8", 8 ≤ ratio < Inf; value=ratio,
            message="<dH^2> = $(round(q6, sigdigits=3)), $(round(q12, sigdigits=3))")
    end
    s1 = hmc("seed1", ["beta=5.5", "tau=1.0", "nsteps=10", "ntherm=0", "ntraj=20", "seed=1"])
    s2 = hmc("seed2", ["beta=5.5", "tau=1.0", "nsteps=10", "ntherm=0", "ntraj=20", "seed=2"])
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
