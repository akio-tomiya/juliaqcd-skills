Write a Julia script `run.jl` in the working folder that generates SU(3)
gauge configurations on a 4 × 4 × 4 × 4 lattice with one dynamical
staggered fermion field, not rooted (four tastes), by hybrid Monte Carlo,
using JuliaQCD v1. The target distribution is

    exp(−S_g[U]) det D[U],

with the Wilson gauge action (periodic gauge links)

    S_g = β Σ_x Σ_{μ<ν} (1 − Re tr U_μν(x) / 3)

and the one-link (Kogut–Susskind) staggered operator with mass m,

    (Dχ)(x) = m χ(x) + ½ Σ_μ η_μ(x) [U_μ(x) χ(x+μ̂) − U_μ(x−μ̂)† χ(x−μ̂)],
    η_μ(x) = (−1)^(x_1 + … + x_{μ−1})   (coordinates counted from 0),

with fermion boundary phases (1, 1, 1, −1): periodic in the first three
directions and antiperiodic in the fourth (a hop across the boundary in
the fourth direction carries a factor −1). det D is real and positive for
m > 0, and det D = det (D†D)_ee, the determinant of D†D restricted to the
even sites (x_1 + x_2 + x_3 + x_4 even). Each trajectory refreshes the
momenta and the pseudofermion field, integrates the molecular dynamics
over a trajectory of length τ with `nsteps` steps of a reversible,
area-preserving integrator (inner steps for the gauge force within each of
the `nsteps` steps are allowed), and accepts or rejects with the Metropolis
test on ΔH = H(end) − H(start), where H includes the pseudofermion action.
The starting configuration is your choice.

The script must take these arguments:

    julia --project=ENV run.jl beta=5.0 mass=1.0 tau=1.0 nsteps=10 ntherm=50 ntraj=400 seed=1 out=history.csv

and write `out`, a CSV file with the header line `traj,dH,accepted,plaquette`
and one line per trajectory after the first `ntherm` trajectories (these
are run but not written): the trajectory number, ΔH of that trajectory's
proposal, 1 or 0 for accepted, and the average plaquette Re tr U_μν / 3
(averaged over all sites and planes) after the accept/reject step.
Different seeds must give independent runs.

Then use your script to estimate the average plaquette at β = 5.0,
m = 1.0 with a statistical error, and write it to `answer.toml`:

```toml
plaquette = 0.0
plaquette_error = 0.0
```
