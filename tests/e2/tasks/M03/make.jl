# M03 inputs: conf_1 a rough SU(3) 4^4 field; conf_2 a smooth field with a
# charge near ±0.5: Gaugefields' SU(2)-embedded one-instanton configuration
# (radius 2 or 3, sign from the seed), every link multiplied by a small
# random SU(3) element, then a random gauge transformation.
#   julia --project=ENV make.jl work=<folder> seed=<int>
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
using .Fixture
using Gaugefields
using Random
const R = Fixture.E2Ref

a = Dict(split.(ARGS, '='; limit=2))
rng = Xoshiro(parse(Int, a["seed"]))
L = (4, 4, 4, 4)
Fixture.write_config(joinpath(a["work"], "conf_1.jld2"), R.rough_field(rng, L, 3; ε=0.35))

radius = rand(rng, (2, 3))
sgn = rand(rng, (-1, 1))
Ui = Oneinstanton_SUN_embedded(3, L...; radius, sign=sgn, isMPILattice=true, PEs=(1, 1, 1, 1), verbose_level=0)
tmp = mktempdir()
save_configuration(joinpath(tmp, "instanton.jld2"), Ui)
inst = Fixture.read_links(joinpath(tmp, "instanton.jld2"))
for μ in 1:4, x in CartesianIndices(L)
    inst[μ][:, :, x] = R.near_identity(rng, 3, 0.05) * inst[μ][:, :, x]
end
inst = R.gauge_transform(inst, R.random_gauge(rng, L, 3))
abs(R.topological_charge(inst)) > 0.3 || error("the smooth configuration has |Q| ≤ 0.3")
Fixture.write_config(joinpath(a["work"], "conf_2.jld2"), inst)
