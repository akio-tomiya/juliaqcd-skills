# A01 history, shared by make.jl and grade.jl (the grader regenerates the
# truth from the seed; nothing about it is written next to the agent's work).
#   x_t = μ + y_t + A exp(−t / t_c),  y_t = φ y_{t−1} + σ_e ε_t,  t = 1..N
# μ uniform in [0.55, 0.60], stationary standard deviation s = 0.002,
# φ = 0.95 (τ_int = (1 + φ) / (2(1 − φ)) = 19.5), A = 150 s, t_c = 150,
# N = 20000.
using Random

function a01_series(seed)
    rng = Xoshiro(seed)
    N, φ, s, tc = 20000, 0.95, 0.002, 150.0
    μ = 0.55 + 0.05 * rand(rng)
    A = 150s
    σe = s * sqrt(1 - φ^2)
    y = s * randn(rng)
    x = Vector{Float64}(undef, N)
    for t in 1:N
        y = φ * y + σe * randn(rng)
        x[t] = μ + y + A * exp(-t / tc)
    end
    return (; μ, s, φ, N, x)
end
