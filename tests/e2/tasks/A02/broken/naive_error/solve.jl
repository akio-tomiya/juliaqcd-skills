# A02 broken: the error from the fit's covariance with independent errors per
# time (no resampling; the correlation between times is ignored).
using Printf
using LinearAlgebra

lines = readlines("correlators.csv")[2:end]
C = permutedims(reduce(hcat, [parse.(Float64, split(l, ',')[2:end]) for l in lines]))
N, T = size(C)
t1, t2 = 6, 8
ts = t1:t2
fold(X) = [(X[i, t+1] + X[i, mod(T - t, T)+1]) / 2 for i in axes(X, 1), t in ts]
F = fold(C)
w = 1 ./ vec(sum(abs2, F .- sum(F; dims=1) ./ N; dims=1) ./ (N * (N - 1)))   # fixed weights

function fit(c)
    m = log(c[1] / c[2])                          # starting values
    A = c[1] / (exp(-m * ts[1]) + exp(-m * (T - ts[1])))
    for _ in 1:100
        g = [exp(-m * t) + exp(-m * (T - t)) for t in ts]
        dg = [-t * exp(-m * t) - (T - t) * exp(-m * (T - t)) for t in ts]
        J = hcat(g, A .* dg)
        r = c .- A .* g
        δ = (J' * Diagonal(w) * J) \ (J' * Diagonal(w) * r)
        A += δ[1]
        m += δ[2]
        abs(δ[2]) < 1e-14 && break
    end
    return m
end

mean_rows(X) = vec(sum(X; dims=1)) ./ size(X, 1)
m = fit(mean_rows(F))
g = [exp(-m * t) + exp(-m * (T - t)) for t in ts]
A = sum(w .* g .* mean_rows(F)) / sum(w .* g .^ 2)
J = hcat(g, [A * (-t * exp(-m * t) - (T - t) * exp(-m * (T - t))) for t in ts])
e = sqrt(inv(J' * Diagonal(w) * J)[2, 2])
open("answer.toml", "w") do io
    @printf(io, "mass = %.10f\nmass_error = %.10f\nfit_tmin = %d\nfit_tmax = %d\n", m, e, t1, t2)
end
