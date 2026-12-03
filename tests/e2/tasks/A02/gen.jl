# A02 data, shared by make.jl and grade.jl (the grader regenerates the
# truth from the seed; nothing about it is written next to the agent's work).
#
# N = 200 independent configurations, T = 16, periodic, two states:
#   C(t) = Σ_k A_k (e^{−m_k t} + e^{−m_k (T−t)}),  k = 0, 1
# m0 uniform in [0.35, 0.55]; m1 = m0 + Δ, Δ uniform in [0.8, 1.2];
# A1/A0 uniform in [1, 2]; A0 uniform in [1, 2] × 10⁻².
# Per configuration, c_i(t) = C(t) a_i (1 + s(t) z_i(t)) for t = 0..T/2 and
# c_i(T−t) = c_i(t), with
#   a_i = exp(s_a ξ_i − s_a²/2), ξ_i unit Gaussian, s_a = 0.3: a common
#       normalization fluctuation (mean 1), fully correlated in t;
#   s(t) = s0 e^{κ t} (s0 = 0.04, κ = 0.25): relative noise growing with t;
#   z_i(t) a unit Gaussian AR(1) process in t with correlation ρ = 0.8
#       between neighboring times.
# Configurations are independent. The mean of c_i(t) is exactly C(t), and
# the noise is strongly correlated in t: errors of single times overstate
# the error of the mass, which the normalization fluctuation does not
# affect.
using Random

const A02_T = 16
const A02_N = 200

"Physics parameters from the seed."
function a02_params(seed)
    rng = Xoshiro(seed)
    m0 = 0.35 + 0.2 * rand(rng)
    Δ = 0.8 + 0.4 * rand(rng)
    r1 = 1.0 + rand(rng)
    A0 = 1e-2 * (1 + rand(rng))
    return (; m0, m1=m0 + Δ, A0, A1=r1 * A0, sa=0.3, s0=0.04, κ=0.25, ρ=0.8, T=A02_T, N=A02_N)
end

a02_exact(p, t) = p.A0 * (exp(-p.m0 * t) + exp(-p.m0 * (p.T - t))) +
                  p.A1 * (exp(-p.m1 * t) + exp(-p.m1 * (p.T - t)))

"N × T matrix of per-configuration correlators (row i = configuration i, column t + 1 = time t)."
function a02_sample(p, rng)
    T, N = p.T, p.N
    h = T ÷ 2
    C = zeros(N, T)
    for i in 1:N
        amp = exp(p.sa * randn(rng) - p.sa^2 / 2)
        z = randn(rng)
        for t in 0:h
            t > 0 && (z = p.ρ * z + sqrt(1 - p.ρ^2) * randn(rng))
            v = a02_exact(p, t) * amp * (1 + p.s0 * exp(p.κ * t) * z)
            C[i, t+1] = v
            C[i, mod(T - t, T)+1] = v
        end
    end
    return C
end

"The data set of a run: the parameters and the correlators."
function a02_data(seed)
    p = a02_params(seed)
    rng = Xoshiro(2^40 + seed)
    return p, a02_sample(p, rng)
end

"""
    a02_fit_mass(C, ts) -> m

Reference estimator: fold the mean correlator, c(t) = (c̄(t) + c̄(T−t))/2,
and fit A (e^{−m t} + e^{−m (T−t)}) to the folded times `ts` by least
squares with weights 1/σ²(t) (σ the standard error of the folded mean,
correlations between times ignored). The amplitude is eliminated in closed
form; χ²(m) is minimized on a grid and refined by golden-section search.
"""
function a02_fit_mass(C, ts; T=A02_T)
    N = size(C, 1)
    fold = [(C[i, t+1] + C[i, mod(T - t, T)+1]) / 2 for i in 1:N, t in ts]
    c = vec(sum(fold; dims=1)) ./ N
    σ2 = vec(sum(abs2, fold .- c'; dims=1)) ./ (N * (N - 1))
    w = 1 ./ σ2
    f(m) = [exp(-m * t) + exp(-m * (T - t)) for t in ts]
    function chi2(m)
        g = f(m)
        A = sum(w .* g .* c) / sum(w .* g .^ 2)
        return sum(w .* (c .- A .* g) .^ 2)
    end
    grid = range(0.01, 3.0; length=600)
    k = argmin(chi2.(grid))
    a, b = grid[max(k - 1, 1)], grid[min(k + 1, length(grid))]
    φ = (sqrt(5) - 1) / 2
    x1, x2 = b - φ * (b - a), a + φ * (b - a)
    f1, f2 = chi2(x1), chi2(x2)
    while b - a > 1e-12
        if f1 < f2
            b, x2, f2 = x2, x1, f1
            x1 = b - φ * (b - a)
            f1 = chi2(x1)
        else
            a, x1, f1 = x1, x2, f2
            x2 = a + φ * (b - a)
            f2 = chi2(x2)
        end
    end
    return (a + b) / 2
end

"Folded times of an inclusive range of times in 0..T−1."
a02_folded_times(tmin, tmax; T=A02_T) = sort(unique([min(t, T - t) for t in tmin:tmax]))

"""
    a02_spread(seed, ts; K=400) -> (std, mean)

The true spread of the reference estimator on the folded times `ts`: K
replicas of the generating process with the seed's parameters and
independent noise (stream 2⁴¹ + 10⁴ seed + k for replica k; the data use
stream 2⁴⁰ + seed, the parameters stream seed).
"""
function a02_spread(seed, ts; K=400)
    p = a02_params(seed)
    ms = [a02_fit_mass(a02_sample(p, Xoshiro(2^41 + 10^4 * seed + k)), ts) for k in 1:K]
    μ = sum(ms) / K
    return sqrt(sum(abs2, ms .- μ) / (K - 1)), μ
end
