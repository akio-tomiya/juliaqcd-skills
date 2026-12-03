# G03 oracle, second part: <P> and <R> at β = 2.2 from two runs, errors by binning.
using Printf
for s in (11, 12)
    run(`$(Base.julia_cmd()) --project=$(Base.active_project()) run.jl beta=2.2 tau=1.0 nsteps=20 ntherm=100 ntraj=600 seed=$s out=prod_$s.csv`)
end
function binned(col)
    bins = Float64[]
    for s in (11, 12)
        v = [parse(Float64, split(l, ',')[col]) for l in readlines("prod_$s.csv")[2:end]]
        n = length(v) ÷ 10
        append!(bins, [sum(v[(i-1)*n+1:i*n]) / n for i in 1:10])
    end
    m = sum(bins) / length(bins)
    return m, sqrt(sum(abs2, bins .- m) / (length(bins) * (length(bins) - 1)))
end
p, ep = binned(4)
q, eq = binned(5)
open("answer.toml", "w") do io
    @printf(io, "plaquette = %.8f\nplaquette_error = %.8f\nrectangle = %.8f\nrectangle_error = %.8f\n", p, ep, q, eq)
end
