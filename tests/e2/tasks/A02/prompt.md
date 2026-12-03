`correlators.csv` in the working folder holds a meson two-point function
C(t) measured on 200 gauge configurations: one line per configuration, with
the columns `config,C0,C1,...,C15`, where `Ct` is C(t) on that
configuration for t = 0, 1, …, 15. The time extent is T = 16 with periodic
boundary conditions, so C(t) is symmetric about t = 8, and at large
distances from the source it has the form

    C(t) = A (e^{−m t} + e^{−m (T−t)}),

with m the ground-state mass in lattice units. Excited states contribute
at small t (and at t close to T). The configurations are statistically
independent (no autocorrelation between them); the values at different t on
the same configuration are correlated.

Estimate the ground-state mass m with a reliable statistical error. Choose
the range of times so that excited-state contributions are negligible
compared with the statistical error. Write `answer.toml`:

```toml
mass = 0.0
mass_error = 0.0
fit_tmin = 0   # the first and last time t (0..15, inclusive) whose
fit_tmax = 0   # values C(t) enter your estimate
```
