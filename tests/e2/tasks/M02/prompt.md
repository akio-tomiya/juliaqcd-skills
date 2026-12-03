The working folder contains two SU(2) gauge configurations, `conf_1.jld2`
and `conf_2.jld2`, on a 4 × 4 × 4 × 6 lattice (directions x, y, z, t; t is
the fourth direction, of extent 6), saved by JuliaQCD v1. Boundary
conditions are periodic.

For each configuration compute the rectangular Wilson loops W(R, T) for
R = 1, 2 and T = 1, 2:

- the loop has R links in a spatial direction μ (x, y, or z) and T links in
  the t direction: starting at x it goes R steps along +μ, T steps along +t,
  R steps along −μ, and T steps along −t;
- W(R, T) = Re tr(product of the links around the loop) / 2, averaged over
  all lattice sites x and over the three spatial directions μ (1 for unit
  links).

Write the results to `answer.toml` in the working folder, one table per
configuration, in full double precision. The key `W_R_T` holds W(R, T)
(so `W_1_2` has R = 1 and T = 2):

```toml
[conf_1]
W_1_1 = 0.0
W_1_2 = 0.0
W_2_1 = 0.0
W_2_2 = 0.0

[conf_2]
...
```
