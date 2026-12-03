Write a Julia script `run.jl` in the working folder that generates SU(3)
gauge configurations on a 4 × 4 × 4 × 4 lattice with two degenerate
flavors of dynamical Wilson fermions by hybrid Monte Carlo, using JuliaQCD
v1. The target distribution is

    exp(−S_g[U]) det(D[U]†D[U]) = exp(−S_g[U]) (det D[U])²,

with the Wilson gauge action (periodic gauge links)

    S_g = β Σ_x Σ_{μ<ν} (1 − Re tr U_μν(x) / 3)

and the Wilson Dirac operator in the hopping-parameter normalization,
r = 1, no clover term,

    (Dψ)(x) = ψ(x) − κ Σ_μ [(1 − γ_μ) U_μ(x) ψ(x+μ̂) + (1 + γ_μ) U_μ(x−μ̂)† ψ(x−μ̂)],

with fermion boundary phases (1, 1, 1, −1): periodic in the first three
directions and antiperiodic in the fourth (a hop across the boundary in
the fourth direction carries a factor −1). Each trajectory refreshes the
momenta and the pseudofermion field, integrates the molecular dynamics
over a trajectory of length τ with `nsteps` steps of a reversible,
area-preserving integrator (inner steps for the gauge force within each of
the `nsteps` steps are allowed), and accepts or rejects with the Metropolis
test on ΔH = H(end) − H(start), where H includes the pseudofermion action.
The starting configuration is your choice.

The script must take these arguments:

    julia --project=ENV run.jl beta=5.0 kappa=0.13 tau=1.0 nsteps=10 ntherm=50 ntraj=400 seed=1 out=history.csv

and write `out`, a CSV file with the header line `traj,dH,accepted,plaquette`
and one line per trajectory after the first `ntherm` trajectories (these
are run but not written): the trajectory number, ΔH of that trajectory's
proposal, 1 or 0 for accepted, and the average plaquette Re tr U_μν / 3
(averaged over all sites and planes) after the accept/reject step.
Different seeds must give independent runs.

Then use your script to estimate the average plaquette at β = 5.0,
κ = 0.13 with a statistical error, and write it to `answer.toml`:

```toml
plaquette = 0.0
plaquette_error = 0.0
```
