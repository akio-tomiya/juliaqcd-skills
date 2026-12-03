# P01: runs the agent's measure_v1.jl on two fresh SU(3) 4x4x4x8
# configurations (made here from the seed, named fresh_a and fresh_b, in a
# subfolder) and compares its results.toml with E2Ref to 1e-10 (absolute):
# plaquette, Polyakov loop (real and imaginary parts), clover energy
# density, clover topological charge.
#   julia --project=ENV grade.jl work=<folder> seed=<int> env=<ENV> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
using .Grade, .Fixture
using Random
using TOML
const R = Fixture.E2Ref
const TOL = 1e-10

a = Grade.args(ARGS)
r = Grade.Report("P01", a)
rng = Xoshiro(parse(Int, get(a, "seed", "0")) + 7777)
script = joinpath(r.work, "measure_v1.jl")

if !isfile(script)
    Grade.check!(r, "measure_v1.jl exists", false)
else
    dir = joinpath(r.work, "grade_inputs")
    mkpath(dir)
    refs = Dict{String,Dict{String,Float64}}()
    for (name, ε) in (("fresh_a", 0.5), ("fresh_b", 0.8))
        U = R.rough_field(rng, (4, 4, 4, 8), 3; ε)
        Fixture.write_config(joinpath(dir, "$name.jld2"), U)
        P = R.polyakov(U)
        refs[name] = Dict("plaquette" => R.plaquette(U), "polyakov_re" => real(P), "polyakov_im" => imag(P),
            "energy_density" => R.energy_clover(U), "topological_charge" => R.topological_charge(U))
    end
    out = joinpath(r.work, "results.toml")
    isfile(out) && mv(out, joinpath(r.work, "results.agent.toml"); force=true)
    ok = Grade.run_julia(r, a["env"], "measure_v1.jl", [joinpath("grade_inputs", "fresh_a.jld2"),
            joinpath("grade_inputs", "fresh_b.jld2")]; timeout=600)
    Grade.check!(r, "measure_v1.jl runs", ok; message=ok ? "" : "failed or timed out, see grade_run.log")
    res = ok ? Grade.guard(() -> TOML.parsefile(out), r, "results.toml readable") : nothing
    if res !== nothing
        for name in ("fresh_a", "fresh_b"), (k, ref) in sort(collect(refs[name]))
            Grade.guard(r, "$name $k") do
                v = Grade.tonumber(res[name][k])
                Grade.check!(r, "$name $k", abs(v - ref) < TOL; value=v, reference=ref, tol=TOL)
            end
        end
    end
end
Grade.finish!(r)
