# M06: the 6 eigenvalues of smallest |λ| of the Wilson operator (κ = 0.15)
# against all eigenvalues of the dense E2RefFermion matrix. Checks, with an
# absolute tolerance of 1e-6:
#   - six entries, sorted by |λ|;
#   - each is an eigenvalue (each matched to a different one);
#   - their |λ| are the six smallest |λ| (eigenvalues come in pairs λ, λ*
#     of equal |λ|, so the set is judged by its magnitudes).
#   julia --project=ENV grade.jl work=<folder> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "E2RefFermion.jl"))
using .Grade, .Fixture, .E2RefFermion
using LinearAlgebra
BLAS.set_num_threads(1)

const TOL = 1e-6
r = Grade.Report("M06", Grade.args(ARGS))
links = Fixture.read_links(joinpath(r.work, "conf.jld2"))
λ = E2RefFermion.wilson_eigenvalues(links; kappa=0.15, r=1.0, csw=0.0, bc=(1, 1, 1, -1))
λ = λ[sortperm(abs.(λ))]
Grade.guard(r, "answer.toml") do
    ans = Grade.read_answer(r)
    re, im = Grade.tonumber.(ans["re"]), Grade.tonumber.(ans["im"])
    length(re) == length(im) == 6 || error("re and im must have 6 entries each")
    v = complex.(re, im)
    Grade.check!(r, "six eigenvalues sorted by |λ|", all(diff(abs.(v)) .>= -1e-9); value=abs.(v))
    used = falses(length(λ))
    dist = 0.0
    for z in v
        d, j = findmin(k -> used[k] ? Inf : abs(λ[k] - z), eachindex(λ))
        used[j] = true
        dist = max(dist, d)
    end
    Grade.check!(r, "each is an eigenvalue of D", dist < TOL; value=dist, tol=TOL)
    dm = maximum(abs.(sort(abs.(v)) .- abs.(λ[1:6])))
    Grade.check!(r, "their |λ| are the six smallest", dm < TOL; value=sort(abs.(v)), reference=abs.(λ[1:7]),
        max_difference=dm, tol=TOL)
end
Grade.finish!(r)
