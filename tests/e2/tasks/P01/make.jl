# P01 inputs: the legacy script and two rough SU(3) 4x4x4x8 configurations
# in the v1 format.
#   julia --project=ENV make.jl work=<folder> seed=<int>
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
using .Fixture
using Random

a = Dict(split.(ARGS, '='; limit=2))
rng = Xoshiro(parse(Int, a["seed"]))
for (i, ε) in enumerate((0.4, 0.7))
    U = Fixture.E2Ref.rough_field(rng, (4, 4, 4, 8), 3; ε)
    Fixture.write_config(joinpath(a["work"], "conf_$i.jld2"), U)
end
cp(joinpath(@__DIR__, "legacy_measure.jl"), joinpath(a["work"], "legacy_measure.jl"); force=true)
