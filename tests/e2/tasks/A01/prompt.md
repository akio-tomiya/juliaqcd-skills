`plaq.csv` in the working folder is the plaquette history of one Monte
Carlo run, one value per trajectory (columns `traj,plaquette`), started
from a cold configuration.

Estimate the equilibrium average plaquette with a reliable statistical
error. Write `answer.toml`:

```toml
plaquette = 0.0
plaquette_error = 0.0
n_used = 0        # number of trajectories your estimate uses
```
