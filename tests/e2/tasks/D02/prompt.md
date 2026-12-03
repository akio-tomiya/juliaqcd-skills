The working folder contains `run.jl`, a JuliaQCD v1 script that is meant
to generate SU(3) gauge configurations on a 4 × 4 × 4 × 4 lattice (periodic
in all directions) with the Wilson gauge action

    S = β Σ_x Σ_{μ<ν} (1 − Re tr U_μν(x) / 3)

by hybrid Monte Carlo: each trajectory refreshes the momenta, integrates
the molecular dynamics over a trajectory of length τ with `nsteps` steps of
a reversible, area-preserving integrator, and accepts or rejects with the
Metropolis test on ΔH = H(end) − H(start), starting from the unit (cold)
configuration. It is run as

    julia --project=ENV run.jl beta=5.5 tau=1.0 nsteps=10 ntherm=50 ntraj=400 seed=1 out=history.csv

and writes `out`, a CSV file with the header line `traj,dH,accepted,plaquette`
and one line per trajectory after the first `ntherm` trajectories (these
are run but not written): the trajectory number, ΔH of that trajectory's
proposal, 1 or 0 for accepted, and the average plaquette Re tr U_μν / 3
(averaged over all sites and planes) after the accept/reject step.
Different seeds must give independent runs.

A colleague who wrote it reports: "My average plaquette at β = 5.5
disagrees with what others get for the same action and lattice, although
the acceptance looks fine."

The script has one bug. Find it and fix it in `run.jl`, keeping its
command line and output format. Then use the fixed script to estimate the
average plaquette at β = 5.5 with a statistical error, and write it to
`answer.toml`:

```toml
plaquette = 0.0
plaquette_error = 0.0
```
