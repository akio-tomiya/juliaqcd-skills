`legacy_measure.jl` in the working folder is a measurement script written
for Gaugefields before v1 (the pre-v1 API). It reads SU(3) configurations
on a 4 × 4 × 4 × 8 lattice that were saved with the old `saveU`, and prints
one line per file. It does not run in the installed JuliaQCD v1
environment, and the configurations you will be given are in the v1 format:
`conf_1.jld2` and `conf_2.jld2` in the working folder are two examples,
saved by JuliaQCD v1 (`save_configuration`).

Port the script to JuliaQCD v1 as `measure_v1.jl` in the working folder,
using the v1 interface. It must run as

    julia --project=ENV measure_v1.jl path/to/a.jld2 path/to/b.jld2 ...

on any number of SU(3) 4 × 4 × 4 × 8 configurations in the v1 format given
on the command line, and write `results.toml` in the current directory, one
table per input file, named by the file name without its directory and
extension (`path/to/a.jld2` → `[a]`), with the same five numbers the legacy
script prints, in full double precision:

```toml
[a]
plaquette = 0.0
polyakov_re = 0.0
polyakov_im = 0.0
energy_density = 0.0
topological_charge = 0.0
```

The numbers have the meaning and normalization of the legacy script
(directions 1, 2, 3, 4 = x, y, z, t; periodic boundary conditions; V = 512
sites):

- plaquette: Re tr U_μν(x) / 3 averaged over all sites and the six planes
  μ < ν (1 for unit links);
- Polyakov loop: tr(U_t(x⃗,1) U_t(x⃗,2) ⋯ U_t(x⃗,8)) / 3 averaged over the 64
  spatial sites x⃗ (a complex number);
- energy_density: E = −(1/V) Σ_x Σ_{μ<ν} tr(F_μν(x) F_μν(x)), with the
  clover field strength F_μν(x) = TA(Q_μν(x)) / 4, Q_μν(x) the sum of the
  four plaquettes in the (μ, ν) plane that start and end at x (the four
  clover leaves of the script), and TA(M) = (M − M†)/2 − tr(M − M†)/6 · 1;
- topological_charge: Q = −1/(32π²) Σ_x Σ_{μ,ν,ρ,σ} ε_μνρσ tr(F_μν(x) F_ρσ(x))
  with the same F_μν and ε_1234 = +1.

Run your script on the two example configurations, so that `results.toml`
holds their results.
