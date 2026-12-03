# M01 inputs: three rough SU(3) 4x4x4x8 configurations of different roughness.
#   julia --project=ENV make.jl work=<folder> seed=<int>
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
using .Fixture
using Random

a = Dict(split.(ARGS, '='; limit=2))
rng = Xoshiro(parse(Int, a["seed"]))
for (i, ε) in enumerate((0.35, 0.6, 0.9))
    U = Fixture.E2Ref.rough_field(rng, (4, 4, 4, 8), 3; ε)
    Fixture.write_config(joinpath(a["work"], "conf_$i.jld2"), U)
end
