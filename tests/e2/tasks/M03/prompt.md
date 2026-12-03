The working folder contains two SU(3) gauge configurations, `conf_1.jld2`
and `conf_2.jld2`, on a 4 × 4 × 4 × 4 lattice (directions 1, 2, 3, 4 =
x, y, z, t), saved by JuliaQCD v1. Boundary conditions are periodic.

For each configuration compute the clover energy density E and the clover
topological charge Q, defined as follows.

- The clover sum Q_μν(x) is the sum of the four plaquettes in the (μ, ν)
  plane that start and end at x, all with the same orientation:

      Q_μν(x) = U_μ(x) U_ν(x+μ̂) U_μ(x+ν̂)† U_ν(x)†
              + U_ν(x) U_μ(x+ν̂−μ̂)† U_ν(x−μ̂)† U_μ(x−μ̂)
              + U_μ(x−μ̂)† U_ν(x−μ̂−ν̂)† U_μ(x−μ̂−ν̂) U_ν(x−ν̂)
              + U_ν(x−ν̂)† U_μ(x−ν̂) U_ν(x+μ̂−ν̂) U_μ(x)†

- The field strength is F_μν(x) = TA(Q_μν(x)) / 4, where TA is the
  traceless anti-Hermitian part, TA(M) = (M − M†)/2 − tr(M − M†)/6 · 1.
- E = −(1/V) Σ_x Σ_{μ<ν} tr(F_μν(x) F_μν(x)), with V = 256 the number of
  sites (E ≥ 0, and E = 0 for unit links).
- Q = −1/(32π²) Σ_x Σ_{μ,ν,ρ,σ} ε_μνρσ tr(F_μν(x) F_ρσ(x)), with
  ε_1234 = +1 and the sum over all 4⁴ index combinations.

Write the results to `answer.toml` in the working folder, one table per
configuration, in full double precision:

```toml
[conf_1]
energy_density = 0.0
topological_charge = 0.0

[conf_2]
...
```
