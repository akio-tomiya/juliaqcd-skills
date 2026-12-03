The working folder contains one SU(3) gauge configuration, `conf.jld2`, on a
4 × 4 × 4 × 8 lattice (directions x, y, z, t; t is the fourth direction, of
extent 8), saved by JuliaQCD v1.

Compute the pion correlator of Wilson fermions on it, from a point source
at the origin (the site whose four indices are all 1):

    C(t) = Σ_x⃗ Σ_{a,α,b,β} |S_{aα,bβ}(x⃗, t; 0)|²,   t = 0, 1, …, 7.

S = D⁻¹ is the quark propagator from the origin; the sum runs over the 64
spatial sites x⃗ of time slice t and over all colors a, b and spins α, β of
the sink and the source (12 × 12 components). D is the Wilson Dirac
operator in the hopping-parameter normalization,

    (Dψ)(x) = ψ(x) − κ Σ_μ [(r − γ_μ) U_μ(x) ψ(x+μ̂) + (r + γ_μ) U_μ(x−μ̂)† ψ(x−μ̂)],

with κ = 0.12, r = 1, and no clover term (c_SW = 0). The fermion boundary
phases are (1, 1, 1, −1): periodic in x, y, z, and antiperiodic in t (a
hop across the boundary in t carries a factor −1). t = 0 is the time slice
of the source.

Each C(t) must be accurate to a relative 1e-8 or better. Write
`answer.toml` in the working folder, in full double precision:

```toml
C = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]   # C(0), C(1), …, C(7)
```
