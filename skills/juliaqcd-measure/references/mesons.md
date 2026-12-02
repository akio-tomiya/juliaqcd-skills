# Wilson and Wilson–clover fermions: conventions and checks

For meson correlators with `check_fermion.jl`, `check_dynamical.jl`,
`measure_mesons.jl`, and `analyze_mesons.jl`. Versions checked: LatticeDiracOperators 1.1.4,
QCDMeasurements 1.0.1, LatticeMatrices 1.2.9, Gaugefields 1.1.11.

## Conventions

| Item | JuliaQCD v1 |
|---|---|
| Wilson operator | D = 1 − κ Σ_μ [(r − γ_μ) U_μ(x) δ_{x+μ̂,y} + (r + γ_μ) U_μ(x−μ̂)† δ_{x−μ̂,y}], r = 1 |
| κ and the bare mass | κ = 1/(2 m₀ + 8r); the free massless point is κ = 1/8 |
| γ matrices | chiral basis of Bridge++: γ_k = [0 −iσ_k; iσ_k 0], γ_4 = [0 −1; −1 0], γ_5 = γ_1γ_2γ_3γ_4 |
| clover term | −κ c_SW Σ_{μ<ν} γ_μγ_ν F_μν, F_μν = (Q_μν − Q_μν†)/8 with Q the four-leaf clover. Equal to the Sheikholeslami–Wohlert term −(κ c_SW/2) Σ_{μ,ν} σ_μν F̂_μν with σ_μν = (i/2)[γ_μ, γ_ν] and the Hermitian F̂ = −iF |
| boundary phases | default (1, 1, 1, −1): periodic in space, antiperiodic in time |
| meson correlator | C(Δt, p) = −Σ_x e^{−ip·(x−x₀)} tr[Γ₂ S(x,x₀) γ₄Γ₁†γ₄ γ₅S(x,x₀)†γ₅] over x at Δt from the source; for Γ = γ₅ this is Σ tr[S S†] > 0 |
| channels | scalar 1, pseudoscalar γ₅, vector γ_μ, axial γ_μγ₅, tensor [γ_μ, γ_ν]/2 |

Other codes write the operator differently. Grid uses D = (4 + m) − H/2, so
its correlators are 4κ² times these (the QCDMeasurements README states the
comparison). Before comparing with a paper, check its γ basis, its sign of
the hopping term, and whether κ or m₀ is quoted.

## Traps found while writing the checks

- The boundary phases that act are those stored in the fermion field.
  In LatticeDiracOperators 1.1.4,
  `Initialize_pseudofermion_fields(U[1], "Wilson"; boundarycondition=...)`
  drops the keyword and always gives (1, 1, 1, −1), and the
  `"boundarycondition"` entry of the operator parameters is not used. No
  error is raised. From 1.1.5 the keyword reaches the field and a
  mismatched operator entry raises an error (changelog; not tested here).
  `fermion_field` in `fermion_common.jl` calls
  `Initialize_WilsonFermion(U[1]; nowing=true, boundarycondition=...)`,
  which honors it in every version, and checks `x.f.phases`.
- `MesonCorrelatorMeasurement` in QCDMeasurements 1.0.1 accepts only the
  default phases: anything else stops with an AssertionError when measured.
  1.0.2 passes the phases on to the fermion fields (its commits; not tested
  here). Antiperiodic time is the usual choice, so this rarely matters.
- `eps_CG` bounds the squared residual. With the QCDMeasurements default
  1e-14 the true relative residual is about 1e-7, enough for most
  correlators but visible against a 1e-9 comparison. The scripts here use
  1e-20 (about 1e-10) and record the true residual of every configuration
  in `solver.csv`.
- On an Nf = 2 run with stout smearing, a measurement on the thin links
  uses a valid clover operator with the right κ and c_SW and gives smooth
  correlators, but not the sea quarks' operator. `measure_mesons.jl` smears
  with the `rho` and `smear_iterations` of the run's `meta.toml` by
  default; `check_dynamical.jl` compares its operator with the HMC's entry
  by entry. Before 2026-12-02 `measure_mesons.jl` did not smear: folders
  measured on a stout run before then hold thin-link correlators (their
  `meta.toml` has no `rho`).
- After changing the links in place, a clover operator built with
  `LatticeMatrices.WilsonDiracCloverOperator4D` must be refreshed with
  `update_clover!`. The scripts build a new measurement for each
  configuration instead.

## What the checks test

`check_fermion.jl` compares JuliaQCD with `scripts/FermionReference.jl`, an
independent implementation on plain arrays (standard library only), on the
same links and spinors:

| Check | What a failure means |
|---|---|
| γ: Clifford algebra, Hermitian, equal to JuliaQCD | the reference uses another basis; nothing below can be compared |
| spinor round trip and boundary phases | the conversion used by the checks is broken, or the field does not carry the phases asked for |
| Wilson / clover: D ψ and D† ψ equal the reference | κ, r, c_SW, sign, γ basis, boundary phase, or the adjoint |
| γ5 D γ5 = D† | the adjoint is wrong (a property every Wilson-type operator must have) |
| gauge covariance | a hop uses the wrong link or the wrong end of it |
| free field: spectrum | compared with 1 − 2κ Σ cos p ± 2iκ (Σ sin² p)^{1/2}; independent of the γ basis |
| free field: pion correlator equals the Fourier sum | the propagator from a momentum-space sum, a different algorithm from the solver |
| 16 channels × 3 momenta equal the reference | contraction, source position, momentum phase, or solver |
| pion correlator positive | C_PP = Σ tr[S S†] cannot be negative |

`check_dynamical.jl` does the same on two tiny Nf = 2 ensembles from
`hmc_wilson.jl` (Wilson, and clover on stout links): valence links and
operator equal to those of the HMC, stout links equal to a reference
smearing, the 16 channels equal to the reference on those links, and
`measure_mesons.jl` itself at the unitary point.

`selftest_fermion.jl` breaks four things on purpose and confirms the
expected checks fail: periodic instead of antiperiodic time (seen by the
phases, the operator check, and the free spectrum), c_SW halved (seen only by
the reference: γ5-hermiticity and gauge covariance still hold), D used for
D† (seen by the adjoint check and γ5-hermiticity), and the source one site
off (seen only on the rough field: the free field is translation
invariant).

## Staggered valence quarks

`check_staggered.jl` tests the one-link staggered operator and
QCDMeasurements' staggered correlators and condensate against
`FermionReference.jl` (conventions and the table of checks in SKILL.md,
"Staggered fermions"). Traps found while writing it (LatticeDiracOperators
1.1.8, QCDMeasurements 1.0.2):

- The operator is m + ½ Σ η (…): the factor ½ sits in the hops. A code
  that writes 2m + Σ η (…) has twice this D, the same propagator up to a
  factor 2, and the same mass m. Mixing the two (D = m + Σ η (…), or
  2m + ½ Σ η (…)) changes the physics without any error; the check
  `(D + D†)/2 = m` and the free spectrum catch the second form.
- The M1–M8 channels are sign masks on Σ|S|², not γ matrices, and a
  staggered correlator in general also contains a parity partner that
  oscillates as (−1)^Δt. `measure_mesons.jl` and `analyze_mesons.jl` are for
  Wilson-type quarks only.
- `ChiralCondensateMeasurement` multiplies by Nf/4 with the default
  Nf = 2: the value is half of Re tr D⁻¹/V unless Nf is passed.
- `MesonCorrelatorMeasurement` with `fermiontype="Staggered"` accepts only
  the default boundary phases (the staggered field is made without the
  `BoundaryCondition`, and the operator then refuses a different one).
- `EigenvalueMeasurement` stops on the fields of `gauge_configuration`;
  `staggered_dirac_matrix` in `fermion_common.jl` replaces it.

`selftest_staggered.jl` breaks three things on purpose: η₄ without x₃
(the operator stays ε-Hermitian, m + anti-Hermitian, and gauge covariant,
so only the reference, the free spectrum, and the correlators see it), the
mass 2m, and periodic time.

## Not in these scripts yet

Fits of the correlator (a correlated fit with its fit-range dependence
belongs to `juliaqcd-analyze`), the PCAC mass (`PCACMassMeasurement` exists
in QCDMeasurements), smeared sources, disconnected diagrams, domain-wall
and HISQ fermions, an ensemble script for staggered correlators, and
partially quenched valence quarks on Nf = 2
runs (the script measures them and warns, but no check covers them).
