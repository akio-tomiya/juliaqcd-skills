# D02 broken: run.jl left as given.
# D02, second part: the plaquette at β = 5.5 from two runs, error by binning.
using Printf
for s in (11, 12)
    run(`$(Base.julia_cmd()) --project=$(Base.active_project()) run.jl beta=5.5 tau=1.0 nsteps=10 ntherm=100 ntraj=1000 seed=$s out=prod_$s.csv`)
end
x = Float64[]
bins = Float64[]
for s in (11, 12)
    v = [parse(Float64, split(l, ',')[4]) for l in readlines("prod_$s.csv")[2:end]]
    n = length(v) ÷ 10
    append!(bins, [sum(v[(i-1)*n+1:i*n]) / n for i in 1:10])
end
m = sum(bins) / length(bins)
e = sqrt(sum(abs2, bins .- m) / (length(bins) * (length(bins) - 1)))
open("answer.toml", "w") do io
    @printf(io, "plaquette = %.8f\nplaquette_error = %.8f\n", m, e)
end
