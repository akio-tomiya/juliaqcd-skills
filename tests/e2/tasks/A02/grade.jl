# A02: the mass within 4σ of the true ground-state mass m0, and the error
# within [0.6, 1.6] σ, where σ is the true spread, for the agent's fit range,
# of a reference estimator: the folded mean correlator fitted with one cosh
# on the folded times of [fit_tmin, fit_tmax], weights 1/σ²(t) (gen.jl,
# a02_fit_mass). σ is the standard deviation of that estimator over 400
# replicas of the generating process (the seed's parameters, independent
# noise; a02_spread). An estimate whose range starts where the excited state
# still matters is off by many σ; an error from single-time errors without
# resampling overstates σ by a factor of about 2 or more (the noise is
# strongly correlated in t).
#   julia grade.jl work=<folder> seed=<the seed of make.jl> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "gen.jl"))
using .Grade

a = Grade.args(ARGS)
r = Grade.Report("A02", a)
seed = parse(Int, a["seed"])
p = a02_params(seed)
Grade.guard(r, "answer.toml") do
    ans = Grade.read_answer(r)
    m = Grade.tonumber(ans["mass"])
    e = Grade.tonumber(ans["mass_error"])
    t1 = Int(Grade.tonumber(ans["fit_tmin"]))
    t2 = Int(Grade.tonumber(ans["fit_tmax"]))
    0 ≤ t1 < t2 ≤ p.T - 1 || error("fit range [$t1, $t2] is not inside 0..$(p.T - 1) with fit_tmin < fit_tmax")
    ts = a02_folded_times(t1, t2)
    length(ts) ≥ 2 || error("fit range [$t1, $t2] has fewer than two distinct times after folding")
    σ, μ = a02_spread(seed, ts)
    Grade.check!(r, "mass within 4σ of the truth", abs(m - p.m0) < 4σ; value=m, reference=p.m0, sigma=σ,
        z=(m - p.m0) / σ, reference_estimator_bias=(μ - p.m0) / σ, folded_times=ts)
    Grade.check!(r, "error within [0.6, 1.6] σ", 0.6σ ≤ e ≤ 1.6σ; value=e, reference=σ, ratio=e / σ)
end
Grade.finish!(r)
