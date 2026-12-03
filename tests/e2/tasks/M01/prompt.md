The working folder contains three SU(3) gauge configurations, `conf_1.jld2`,
`conf_2.jld2`, and `conf_3.jld2`, on a 4 × 4 × 4 × 8 lattice (directions
x, y, z, t; t is the fourth direction, of extent 8), saved by JuliaQCD v1.

For each configuration compute

1. the average plaquette: Re tr U_μν(x) / 3, averaged over all sites and all
   six planes μ < ν (1 for unit links);
2. the Polyakov loop in the t direction: tr(U_t(x⃗,1) U_t(x⃗,2) ⋯ U_t(x⃗,8)) / 3,
   averaged over the 64 spatial sites x⃗ (a complex number).

Write the results to `answer.toml` in the working folder, one table per
configuration, in full double precision:

```toml
[conf_1]
plaquette = 0.0
polyakov_re = 0.0
polyakov_im = 0.0

[conf_2]
...
```
