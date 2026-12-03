# A01 input: plaq.csv (see gen.jl).
#   julia make.jl work=<folder> seed=<int>
include(joinpath(@__DIR__, "gen.jl"))
using Printf
a = Dict(split.(ARGS, '='; limit=2))
h = a01_series(parse(Int, a["seed"]))
open(joinpath(a["work"], "plaq.csv"), "w") do io
    println(io, "traj,plaquette")
    for (t, v) in enumerate(h.x)
        @printf(io, "%d,%.12f\n", t, v)
    end
end
