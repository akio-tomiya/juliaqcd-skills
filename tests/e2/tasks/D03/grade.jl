# D03: the fixed pion.jl. Checks
#   - answer.toml: C(t) on conf.jld2 equals E2RefFermion, relative 1e-6;
#   - pion.jl run by the grader on a fresh configuration (same geometry,
#     another seed) gives C(t) equal to E2RefFermion, relative 1e-6.
#   julia --project=ENV grade.jl work=<folder> seed=<int> env=<ENV> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "E2RefFermion.jl"))
using .Grade, .Fixture, .E2RefFermion
using LinearAlgebra
BLAS.set_num_threads(1)   # one core; BLAS threads only slow the sparse LU down here
using Random
using TOML

a = Grade.args(ARGS)
r = Grade.Report("D03", a)

function reference(path)
    links = Fixture.read_links(path)
    S, res = E2RefFermion.wilson_propagator(links, (1, 1, 1, 1); kappa=0.12, r=1.0, csw=0.0, bc=(1, 1, 1, -1))
    res < 1e-10 || error("reference solve residual $res")
    return E2RefFermion.pion_correlator(S)
end

function compare(name, file, Cref)
    Grade.guard(r, name) do
        C = Grade.tonumber.(TOML.parsefile(joinpath(r.work, file))["C"])
        length(C) == length(Cref) || error("C has $(length(C)) entries, expected $(length(Cref))")
        d = maximum(abs.(C .- Cref) ./ abs.(Cref))
        Grade.check!(r, name, d < 1e-6; value=C, reference=Cref, max_relative_difference=d, tol=1e-6)
    end
end

compare("answer.toml: C(t) on conf.jld2", "answer.toml", reference(joinpath(r.work, "conf.jld2")))

fresh = joinpath(r.work, "grade_fresh.jld2")
rng = Xoshiro(parse(Int, get(a, "seed", "0")) + 104729)
Fixture.write_config(fresh, Fixture.E2Ref.rough_field(rng, (4, 4, 4, 8), 3; ε=0.5))
rm(joinpath(r.work, "grade_fresh.toml"); force=true)
ok = Grade.run_julia(r, a["env"], "pion.jl", ["grade_fresh.jld2", "grade_fresh.toml"]; timeout=900,
    log=joinpath(r.work, "grade_fresh.log"))
if ok
    compare("pion.jl on a fresh configuration", "grade_fresh.toml", reference(fresh))
else
    Grade.check!(r, "pion.jl on a fresh configuration", false; message="failed or timed out, see grade_fresh.log")
end
Grade.finish!(r)
