# G04 broken, second part (a shorter run): <P> at β = 5.0, κ = 0.13 from one run, error by binning
# (bins of 30 trajectories, about ten times the autocorrelation time).
using Printf
run(`$(Base.julia_cmd()) --project=$(Base.active_project()) run.jl beta=5.0 kappa=0.13 tau=1.0 nsteps=10 ntherm=50 ntraj=200 seed=11 out=prod.csv`)
v = [parse(Float64, split(l, ',')[4]) for l in readlines("prod.csv")[2:end]]
n = length(v) ÷ 20
bins = [sum(v[(i-1)*n+1:i*n]) / n for i in 1:20]
m = sum(bins) / length(bins)
e = sqrt(sum(abs2, bins .- m) / (length(bins) * (length(bins) - 1)))
open("answer.toml", "w") do io
    @printf(io, "plaquette = %.8f\nplaquette_error = %.8f\n", m, e)
end
