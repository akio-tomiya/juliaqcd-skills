Write a Julia script `run.jl` in the working folder that generates SU(3)
gauge configurations on a 4 × 4 × 4 × 4 lattice (periodic in all
directions) with the Iwasaki gauge action

    S = β Σ_x [ c0 Σ_{μ<ν} (1 − Re tr P_μν(x) / 3) + c1 Σ_{μ<ν} Σ_{R ∈ {R_μν(x), R_νμ(x)}} (1 − Re tr R / 3) ],

    c1 = −0.331,   c0 = 1 − 8 c1 = 3.648,

by hybrid Monte Carlo, using JuliaQCD v1. P_μν(x) is the 1 × 1 plaquette in
the (μ, ν) plane at site x. R_μν(x) is the 2 × 1 rectangle at x, two links
long in direction μ and one link in direction ν, and R_νμ(x) the 1 × 2
rectangle, one link in μ and two in ν: every plane μ < ν has both
rectangle orientations at every site. Each trajectory refreshes the
momenta, integrates the molecular dynamics over a trajectory of length τ
with `nsteps` steps of a reversible, area-preserving integrator, and
accepts or rejects with the Metropolis test on ΔH = H(end) − H(start).
The starting configuration is your choice.

The script must take these arguments:

    julia --project=ENV run.jl beta=2.2 tau=1.0 nsteps=20 ntherm=50 ntraj=400 seed=1 out=history.csv

and write `out`, a CSV file with the header line
`traj,dH,accepted,plaquette,rectangle` and one line per trajectory after
the first `ntherm` trajectories (these are run but not written): the
trajectory number, ΔH of that trajectory's proposal, 1 or 0 for accepted,
the average plaquette Re tr P_μν / 3 (averaged over all sites and the six
planes), and the average rectangle Re tr R / 3 (averaged over all sites,
the six planes, and both orientations), both after the accept/reject step.
Different seeds must give independent runs.

Then use your script to estimate the average plaquette and the average
rectangle at β = 2.2 with statistical errors, and write them to
`answer.toml`:

```toml
plaquette = 0.0
plaquette_error = 0.0
rectangle = 0.0
rectangle_error = 0.0
```
