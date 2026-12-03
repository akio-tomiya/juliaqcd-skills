The working folder contains one SU(3) gauge configuration, `conf.jld2`, on a
4 × 4 × 4 × 4 lattice (directions x, y, z, t; t is the fourth direction),
saved by JuliaQCD v1.

Compute the chiral condensate of one staggered fermion field on it,

    Σ = (1/V) Tr D⁻¹,   V = 256,

where the trace runs over color and site, and D is the one-link
(Kogut–Susskind) staggered Dirac operator of JuliaQCD v1:

    (Dχ)(x) = m χ(x) + ½ Σ_μ η_μ(x) [U_μ(x) χ(x+μ̂) − U_μ(x−μ̂)† χ(x−μ̂)],

with the staggered phases η_μ(x) = (−1)^(x₁+⋯+x_{μ−1}) in zero-based
coordinates (η₁ = 1, η₂ = (−1)^x₁, η₃ = (−1)^(x₁+x₂),
η₄ = (−1)^(x₁+x₂+x₃)), the mass m = 0.05, and fermion boundary phases
(1, 1, 1, −1): periodic in x, y, z, and antiperiodic in t (a hop across the
boundary in t carries a factor −1).

Σ is defined for this single staggered field: no factor for the number of
flavors or tastes. Compute it exactly, not with a stochastic estimator, to
a relative accuracy of 1e-10 or better (Tr D⁻¹ is real for this operator).

Write `answer.toml` in the working folder, in full double precision:

```toml
condensate = 0.0
```
