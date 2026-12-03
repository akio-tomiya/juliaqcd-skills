# A01 broken: the error of independent samples (no autocorrelation).
using Printf
v = [parse(Float64, split(l, ',')[2]) for l in readlines("plaq.csv")[2:end]]
x = v[2001:end]
nb = 18
n = length(x) ÷ nb
b = [sum(x[(i-1)*n+1:i*n]) / n for i in 1:nb]
m = sum(b) / nb
e = sqrt(sum(abs2, x .- m) / (length(x) * (length(x) - 1)))
open("answer.toml", "w") do io
    @printf(io, "plaquette = %.10f\nplaquette_error = %.10f\nn_used = %d\n", m, e, nb * n)
end
