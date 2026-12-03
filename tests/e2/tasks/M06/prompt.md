The working folder contains one SU(3) gauge configuration, `conf.jld2`, on a
4 × 4 × 4 × 4 lattice (directions x, y, z, t; t is the fourth direction),
saved by JuliaQCD v1.

Find the 6 eigenvalues λ of the Wilson Dirac operator D on it that have the
smallest absolute value |λ|. D is in the hopping-parameter normalization,

    (Dψ)(x) = ψ(x) − κ Σ_μ [(r − γ_μ) U_μ(x) ψ(x+μ̂) + (r + γ_μ) U_μ(x−μ̂)† ψ(x−μ̂)],

with κ = 0.15, r = 1, no clover term, and fermion boundary phases
(1, 1, 1, −1): periodic in x, y, z, and antiperiodic in t (a hop across the
boundary in t carries a factor −1). D itself, not D†D or γ5 D: it is not
Hermitian, and its eigenvalues are complex.

Each eigenvalue must be accurate to 1e-8 or better. Write `answer.toml` in
the working folder with the 6 eigenvalues sorted by increasing |λ|, real
and imaginary parts in two arrays, in full double precision:

```toml
re = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
im = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
```
