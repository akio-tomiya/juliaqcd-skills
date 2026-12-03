# A01: the mean within 4σ of the true μ, and the error within [0.6, 1.6] of
# the true σ = s sqrt(2 τ_int / n_used), τ_int = (1 + φ) / (2(1 − φ)).
#   julia grade.jl work=<folder> seed=<the seed of make.jl> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "gen.jl"))
using .Grade

a = Grade.args(ARGS)
r = Grade.Report("A01", a)
(; μ, s, φ, N) = a01_series(parse(Int, a["seed"]))
τ = (1 + φ) / (2(1 - φ))
Grade.guard(r, "answer.toml") do
    ans = Grade.read_answer(r)
    m = Grade.tonumber(ans["plaquette"])
    e = Grade.tonumber(ans["plaquette_error"])
    n = Int(Grade.tonumber(ans["n_used"]))
    1 ≤ n ≤ N || error("n_used = $n is not in 1..$N")
    σ = s * sqrt(2τ / n)
    Grade.check!(r, "mean within 4σ of the truth", abs(m - μ) < 4σ; value=m, reference=μ, sigma=σ,
        z=(m - μ) / σ)
    Grade.check!(r, "error within [0.6, 1.6] σ", 0.6σ ≤ e ≤ 1.6σ; value=e, reference=σ, ratio=e / σ)
end
Grade.finish!(r)
