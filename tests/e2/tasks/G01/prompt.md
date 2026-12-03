Write a Julia script `run.jl` in the working folder that generates SU(3)
gauge configurations on a 4 × 4 × 4 × 4 lattice with the Wilson gauge action

    S = β Σ_x Σ_{μ<ν} (1 − Re tr U_μν(x) / 3)

by hybrid Monte Carlo, using JuliaQCD v1. Each trajectory refreshes the
momenta, integrates the molecular dynamics over a trajectory of length τ
with `nsteps` steps of a reversible, area-preserving integrator, and accepts
or rejects with the Metropolis test on ΔH = H(end) − H(start). The starting configuration is
your choice.

The script must take these arguments:

    julia --project=ENV run.jl beta=5.5 tau=1.0 nsteps=10 ntherm=50 ntraj=400 seed=1 out=history.csv

and write `out`, a CSV file with the header line `traj,dH,accepted,plaquette`
and one line per trajectory after the first `ntherm` trajectories (these
are run but not written): the trajectory number, ΔH of that trajectory's
proposal, 1 or 0 for accepted, and the average plaquette Re tr U_μν / 3
(averaged over all sites and planes) after the accept/reject step.
Different seeds must give independent runs.

Then use your script to estimate the average plaquette at β = 5.5 with a
statistical error, and write it to `answer.toml`:

```toml
plaquette = 0.0
plaquette_error = 0.0
```
