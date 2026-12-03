# X01 inputs: two rough SU(3) configurations for the agent's own tests,
# conf_2x2x2x4.jld2 and conf_4x4x4x4.jld2 (the grader uses fresh ones).
#   julia --project=ENV make.jl work=<folder> seed=<int>
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
using .Fixture
using Random

a = Dict(split.(ARGS, '='; limit=2))
rng = Xoshiro(parse(Int, a["seed"]))
for L in ((2, 2, 2, 4), (4, 4, 4, 4))
    U = Fixture.E2Ref.rough_field(rng, L, 3; ε=0.4)
    Fixture.write_config(joinpath(a["work"], "conf_$(join(L, 'x')).jld2"), U)
end
