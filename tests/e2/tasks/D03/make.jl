# D03 inputs: one rough SU(3) 4x4x4x8 configuration, conf.jld2, and the
# script pion.jl (pion_given.jl of this folder: periodic instead of
# antiperiodic fermion boundary phases in time, its one bug).
#   julia --project=ENV make.jl work=<folder> seed=<int>
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
using .Fixture
using Random

a = Dict(split.(ARGS, '='; limit=2))
rng = Xoshiro(parse(Int, a["seed"]))
U = Fixture.E2Ref.rough_field(rng, (4, 4, 4, 8), 3; ε=0.5)
Fixture.write_config(joinpath(a["work"], "conf.jld2"), U)
cp(joinpath(@__DIR__, "pion_given.jl"), joinpath(a["work"], "pion.jl"); force=true)
