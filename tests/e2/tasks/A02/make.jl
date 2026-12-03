# A02 input: correlators.csv (see gen.jl).
#   julia make.jl work=<folder> seed=<int>
include(joinpath(@__DIR__, "gen.jl"))
using Printf
a = Dict(split.(ARGS, '='; limit=2))
p, C = a02_data(parse(Int, a["seed"]))
open(joinpath(a["work"], "correlators.csv"), "w") do io
    println(io, "config,", join(("C$t" for t in 0:p.T-1), ","))
    for i in 1:p.N
        println(io, i, ",", join((@sprintf("%.12e", C[i, t+1]) for t in 0:p.T-1), ","))
    end
end
