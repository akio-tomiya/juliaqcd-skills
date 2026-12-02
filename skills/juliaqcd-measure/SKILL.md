---
name: juliaqcd-measure
description: "Measure observables on JuliaQCD gauge configurations and get numbers with errors: Wilson loops, the static potential and Creutz ratios, the gradient flow with t0, w0, and the topological charge (SU(N) in 2, 3, or 4 dimensions; t0, w0, and the topological charge in four only), Wilson or Wilson-clover meson correlators with effective masses on quenched or Nf=2 ensembles, the eigenvalues of the Wilson and Wilson-clover Dirac operators, and staggered meson correlators, chiral condensate, and eigenvalues (four dimensions). Every measurement is checked against an independent reference implementation. Use when the user has configurations (for example from juliaqcd-generate) and wants the plaquette, t0, w0, a lattice spacing, the potential or string tension, Q, its histogram, or its susceptibility, a pion, rho, or other meson correlator, an effective mass, or Dirac eigenvalues or low modes. Also use it unasked when measurement code you wrote yourself during a task gives a number you cannot account for."
---

# juliaqcd-measure

Status: on ensembles written by `juliaqcd-generate/scripts/hmc_puregauge.jl`
or `hmc_wilson.jl`, written and tested are the pure-gauge measurements
(Wilson loops W(R,T), the effective potential, Creutz ratios, the Wilson
flow with E(t), t0, w0, and the topological charge after the flow), meson
correlators with Wilson or Wilson–clover valence quarks (point source, all
16 local channels, any momentum) with cosh effective masses, on quenched
and on Nf = 2 ensembles, and the eigenvalues of the Wilson and
Wilson–clover Dirac operators on a configuration (a tested route, not an
ensemble script), and, for one-link staggered fermions, the operator, the
eight local meson correlators, the chiral condensate, and the eigenvalues
on a configuration (tested routes, no ensemble script; see "Staggered
fermions"). Not written yet: fits of correlators, the PCAC mass,
smeared sources, HISQ and domain-wall valence quarks, an ensemble script
and analysis for staggered correlators, smearing of the spatial links for Wilson loops,
Polyakov-loop correlators, gauge fixing, and reading ILDG files.

Input: the scripts read only run folders written by `hmc_puregauge.jl` or
`hmc_wilson.jl` (`meta.toml`, `history.csv`, `checkpoints/conf_N.jld2`).
Configurations from anywhere else (ILDG, NERSC, another code) go through
`juliaqcd-reproduce` first. Paths: `$SKILLS` is the plugin's
`skills` folder, and `env` and `runs/` are in the user's project folder
(entry skill, "Where files go").

Quenched means the configurations come from the pure-gauge action: the
valence quarks see no sea quarks. Say so when reporting meson masses, and
for an Nf = 2 run say whether the valence quarks are at the unitary point.

## Workflow

0. Run `julia $SKILLS/juliaqcd-generate/scripts/monitor.jl runs/NAME`
   (light, standard library only). Do not measure on a run whose monitor
   says FAIL, and report its WARN lines. This applies to every measurement
   below, including meson correlators. A run folder made from outside
   configurations (`juliaqcd-reproduce`) has no HMC history: skip this
   step there and use `therm=0` in the analysis.
1. Fill in the settings table: the run directory, what to measure, the
   largest R and T (default half the extent), the flow step (default
   0.01), the largest flow time (default L²/32, where √(8t) reaches half
   the smallest extent L), and the reference value c = 0.3 for t0 and w0.
   A lattice spacing in fm needs the physical value of √t0 (or w0) and its
   source from the user. Pure gauge theory has no experimental scale, so
   the number depends on the convention the user follows; do not supply
   one.
2. Run the checks with the same group and dimension as the ensemble:
   ```
   julia --project=env $SKILLS/juliaqcd-measure/scripts/check_measure.jl colors=3 lattice=4,4,4,4
   ```
   For other cases keep the group and dimension, for example `colors=2
   lattice=4,6` in two dimensions. Every line must say PASS. About 25
   seconds and 1.7 GB for 4⁴ SU(3) on one core, most of it compilation;
   start it without asking. The environment is the one of
   `juliaqcd-generate` (it includes `Wilsonloop`). Copy the whole `skills`
   folder when moving the scripts; they load files from
   `juliaqcd-generate` and `juliaqcd-extend`.
3. Measure the cost on a few configurations with `stride=` (every n-th
   configuration), for example `stride=40`. `measure_ensemble.jl` prints
   the seconds per configuration; the first one includes compilation. The
   flow dominates. Its cost grows with the volume times the number of flow
   steps, and the default flow range grows like L², so the cost per
   configuration grows roughly like L^(d+2). Measured on one Apple M4
   core for 6⁴ SU(3): 2.7 s per configuration with the default flow range
   (t ≤ 1.16), 5.6 s with the flow to t = 2.5. Turn off what is not
   wanted: `flow=false` for Wilson loops only, `wilson=false` for the flow
   only, and a smaller `flow_tmax` when only t0 is wanted (stop a little
   beyond the t where t²E reaches 0.3, or about 1.5 × t0 for w0). The
   parameters are fixed by the first call, so when t0 is not known yet,
   find it first in a scratch run folder (a copy of `meta.toml`,
   `history.csv`, and one checkpoint) with the default range, then set
   `flow_tmax` for the real run. On large lattices the default range is
   expensive (it grows like L²). Measuring a whole ensemble
   is a production run in the sense of the entry skill: show the user the
   total time and ask before starting, unless it is a few minutes.
4. Measure, on a workstation or cluster node:
   ```
   julia --project=env $SKILLS/juliaqcd-measure/scripts/measure_ensemble.jl run=runs/NAME
   ```
   Options are listed at the top of the script. It writes only to
   `runs/NAME/measure/` and does not touch the configurations. It skips
   configurations already measured, so it can be run again while the chain
   continues, or after the trial with `stride=`; the rows then come out of
   trajectory order, which the analysis handles. A second call with
   different measurement parameters stops instead of mixing them.
5. Analyze (standard library only, runs anywhere the files are):
   ```
   julia $SKILLS/juliaqcd-measure/scripts/analyze_ensemble.jl runs/NAME
   julia $SKILLS/juliaqcd-measure/scripts/analyze_ensemble.jl runs/NAME sqrt_t0_fm=VALUE
   ```
   It drops the thermalization cut of `monitor.jl`, chooses the jackknife
   bin, and prints t0/a², w0/a, √(8t0)/a, the topological charge, W(R,T),
   a V(R) by T, and the Creutz ratios, each with a table of the result
   against the bin size. Report every WARN line. If the error still grows
   with the bin, the ensemble is too short. The bin is capped so that at
   least 20 bins remain, and a WARN says when the cap made the errors too
   small. In that case quote the error from the largest bin in the table,
   say that it rests on few bins, and recommend a longer chain.
   `bin=N` writes `results_binN.toml` and leaves `results.toml` as it is.

   The script gives a V(R) at each T and does not fit it. When a V(R)
   still changes with T at the largest T (a WARN says so), the last value
   is only an upper estimate of the static potential, and a fit of V(R),
   r0, or σ from it is not meaningful; tell the user that this needs
   larger T or smeared spatial links, which this skill does not have yet.
   A Creutz ratio at small R is not the string tension either.

   Two dimensions are different: the Wilson action gives W(R,T) = u(β)^(RT)
   in infinite volume, so σa² = −log u(β) exactly, with no Coulomb term and
   no excited states, and every Creutz ratio and every a V(R) equals it.
   `check_area_law.jl colors=N beta=B` prints u(β) from the Bessel formula;
   compare the measured Creutz ratios with −log u. On a periodic L × T
   lattice large loops get finite-volume corrections (the complement of
   the loop, of area LT − RT, also contributes), so keep RT well below LT/2.

   Example of a full run (6⁴ SU(3), β = 5.7, cold start, 600 trajectories,
   90 configurations after the cut, default flow range): t0/a² = 1.037 ±
   0.048 (clover E) and 0.704 ± 0.048 (plaquette E), w0/a = 1.010 ±
   0.032; with bin 16, t0/a² = 1.03 ± 0.10. The script warned that the bin
   was capped (4 τ_int = 31 configurations), that √(8t0) = 2.9a exceeds a
   quarter of L, that the two forms of E give t0 differing by 32%, and
   that a V(R) has no plateau at T ≤ 2. All four are correct: this lattice
   is too small, too coarse, and too short in T for a scale or a
   potential.

## Meson correlators (four dimensions, quenched or Nf = 2)

The same five steps, with these scripts. Conventions, traps, and what each
check tests are in `references/mesons.md`; read it before comparing with
another code or a paper.

1. Settings table: the run directory, the valence κ and c_SW (0 for the
   unimproved Wilson operator), the smearing of the links the valence
   quarks see, the channels, the momenta, and the source rule. For an Nf = 2
   run (written by `hmc_wilson.jl`; its `meta.toml` has `nf = 2`), add the
   sea κ, c_SW, ρ, and stout steps from `meta.toml` as separate rows, and
   ask whether the valence quarks are at the unitary point (valence = sea,
   the usual choice) or partially quenched:

   | Row | Value | Source |
   |---|---|---|
   | sea κ, c_SW, stout ρ × steps | from `meta.toml` | the run |
   | valence κ, c_SW | the sea values at the unitary point | the user |
   | valence stout ρ × steps | the sea values (the script's default) | the run |

   The trap: at the unitary point the measurement operator must be exactly
   the generation operator, including the stout smearing of the links. A
   clover operator with the right κ and c_SW on thin links is a valid
   operator and gives smooth correlators, so nothing looks wrong.
   `measure_mesons.jl` therefore smears with the `rho` and
   `smear_iterations` of `meta.toml` unless told otherwise (`rho=0` turns
   it off), and prints either "unitary point" or a WARN line that names
   the differences. Report that line. κ and c_SW are physics parameters:
   ask, never fill them in (`measure_mesons.jl` stops without them). For c_SW the user chooses the prescription (tree
   level 1, tadpole-improved, or a nonperturbative formula, which is fitted
   only over a range of β); for κ, quenched Wilson-type quarks have
   exceptional configurations near κ_c, which depends on β and c_SW. Take
   both from the user or a paper they name (entry skill, "Values from the
   literature"). Fermion boundary phases are periodic in space and
   antiperiodic in time; QCDMeasurements 1.0.1 accepts nothing else (1.0.2
   passes other phases on, untested here).
   Channel names: the pion is `pseudoscalar`, the rho is `vector_1`,
   `vector_2`, `vector_3` (averaged by the analysis), and `axial_4` is the
   one the PCAC relation uses; all 16 are in `references/mesons.md`.
2. Checks, with the same number of colors:
   ```
   julia --project=env $SKILLS/juliaqcd-measure/scripts/check_fermion.jl colors=3 lattice=4,4,4,6
   ```
   Every line must say PASS. About 35 seconds and 1.8 GB for SU(3) on one
   core. The environment needs `LatticeDiracOperators` as a direct
   dependency; the environment command of `juliaqcd-generate` includes it,
   and an older environment needs `Pkg.add("LatticeDiracOperators")`.
   For an Nf = 2 run, also run, with the run's κ, c_SW, ρ, and stout steps:
   ```
   julia --project=env $SKILLS/juliaqcd-measure/scripts/check_dynamical.jl colors=3 kappa=K csw=C rho=R smear_iterations=N
   ```
   It generates two tiny Nf = 2 ensembles with `hmc_wilson.jl` (plain
   Wilson, and clover on stout links with the given parameters), reads
   them as `measure_mesons.jl` does, and checks that the valence links and
   operator equal those of the HMC entry by entry, that the stout links
   equal a reference smearing, that the 16 meson channels equal
   `FermionReference.jl` on those links, and that `measure_mesons.jl`
   itself says "unitary point" and writes the reference correlators. About
   3 minutes on one core for SU(3) 4⁴ (2.3 GB in the main process; it also
   starts `hmc_wilson.jl` twice and `measure_mesons.jl` once). The check
   covers clover with stout smearing; other smearings (`juliaqcd-generate`
   has none tested) and partially quenched valence quarks are not covered.
   `selftest_dynamical.jl` runs it on two broken variants (the measurement
   on the thin links of the stout ensemble, and a valence κ 1% above the
   sea κ) and confirms each is caught; about 5 minutes.
3. Cost trial with `stride=`. Measured on one Apple M4 core: 2.7 s per
   configuration for 6⁴ SU(3), Wilson, κ = 0.15, five channels (12
   solves). The cost grows with the volume and with 1/(κ_c − κ). The
   clover term adds little per solve; measure it with the trial.
4. Measure:
   ```
   julia --project=env $SKILLS/juliaqcd-measure/scripts/measure_mesons.jl run=runs/NAME kappa=KAPPA csw=CSW
   ```
   Output goes to `runs/NAME/measure/mesons_kappa<κ>_csw<c_SW>/`; with
   `name=k015` it goes to `measure/mesons_k015/` instead. The folder
   holds `meta.toml`, `mesons.csv` (traj, channel, n1, n2, n3, dt, re, im),
   and
   `solver.csv` with the source and the true solver residual of each
   configuration). The source moves from configuration to configuration by
   a fixed rule, which lowers the autocorrelation.
5. Analyze:
   ```
   julia $SKILLS/juliaqcd-measure/scripts/analyze_mesons.jl runs/NAME name=k015
   ```
   `name=` may be left out when the run has a single `mesons_*` folder; it
   accepts `k015` or `mesons_k015`. It writes `results.toml` in that folder.
   It folds C(Δt) with C(L₄ − Δt), averages the spatial directions of the
   vector and axial channels, and prints the cosh effective mass with a
   binned jackknife, a bin-size table, and WARN lines (no plateau, capped
   bin, exceptional configurations, large residuals, m_π L < 4). There is
   no fit. When m_eff has no plateau, the last value is an upper estimate
   of the mass; say so, and do not quote it as the mass. When the user asks
   for "the mass", give the plateau value of m_eff with its error and the Δt
   range, say that no fit was made, and offer a fit only as glue code
   (`juliaqcd-analyze`).

   Example (6⁴ SU(3), β = 5.7, the ensemble above, Wilson κ = 0.150, 90
   configurations): m_eff of the pion falls 2.28, 1.53, 1.33 over Δt = 0,
   1, 2, with a WARN that there is no plateau. With L₄ = 6 the excited
   states have not died out; this lattice is far too short in time for a
   meson mass.

About step 0: the monitor's WARN on the topological charge concerns the
flow time used during generation and does not affect t0, w0, or the
potential. Its count of independent plaquette values does not measure the
statistics of t0 either: in the example above τ_int of t²E was about 38
trajectories, more than twice that of the plaquette.

## Topological charge: histogram and susceptibility

`analyze_ensemble.jl` prints ⟨Q⟩ and ⟨Q²⟩ (Γ-method errors) at the largest
flow time, the fraction of configurations within 0.2 of an integer, and the
number of changes; it warns when Q never changes. It does not make a
histogram or a susceptibility. For those, write glue code on
`measure/flow.csv` (entry skill, "Requests outside what is tested here"):

- Ask at which flow time to take Q and which definition (`Q_clover` or
  `Q_improved`); show how the result moves between two flow times.
  Q is close to integers only once √(8t) is several lattice spacings.
- χ_t = (⟨Q²⟩ − ⟨Q⟩²)/V in lattice units; t0²χ_t needs t0 from the same
  configurations, with the same bins in one jackknife.
- A histogram: count configurations per bin of Q, with jackknife errors
  over blocks of 4 τ_int (τ_int of Q, which is usually much longer than
  that of the plaquette).
- Before any of this, check that topology is not frozen (the monitor and
  the number of changes above).

## Dirac eigenvalues (Wilson and Wilson–clover, four dimensions)

Tested route, on the links of a checkpoint (for an Nf = 2 run with stout
smearing, on `measurement_links(U, stout_smearing(U; rho, smear_iterations))`
with the values of `meta.toml`, as for the mesons):

```julia
# after the includes of check_eigen.jl (measure_common.jl, fermion_common.jl)
Ds = dirac_matrix(U; κ, cSW, bc=(1, 1, 1, -1))   # JuliaQCD's D as a sparse matrix
λ = QCDMeasurements.Arpack.eigs(Ds; nev=20, sigma=0.0)[1]   # the 20 smallest |λ|
λall = eigvals(Matrix(Ds))                         # all 12V of them, tiny lattices only
```

`dirac_matrix` (in `scripts/fermion_common.jl`) applies JuliaQCD's
operator to each unit vector; Arpack is the one QCDMeasurements loads.
`sigma=0.0` is shift-invert: Arpack works with D⁻¹ through a sparse LU
factorization and returns the eigenvalues closest to 0. Do not use
`which=:SM` with the default `ncv` (what `EigenvalueMeasurement` does):
on three rough 4⁴ SU(3) fields at κ = 0.12 and 0.135, it returned correct
eigenvalues but missed some of the 10 smallest in 4 of the 6 cases (|λ| off
by 4e-3 to 9e-3, no warning) and stopped at the iteration limit in a
fifth, while `sigma=0.0` and `which=:SM, ncv=4nev` found the right ones in
all six.

There is no ensemble script: the loop over configurations is glue code
(entry skill, "Requests outside what is tested here"). Ask for the configurations,
κ, and c_SW; propose the rest as defaults the user can change (D itself,
the 20 eigenvalues of smallest |λ|), and start the check below without
waiting:

```
julia --project=env $SKILLS/juliaqcd-measure/scripts/check_eigen.jl colors=3 lattice=2,2,2,4 kappa=K csw=C
```

Every line must say PASS. About 30 seconds and 1.4 GB on one core for
SU(3) 2×2×2×4 (dimension 384) once the environment is compiled;
`lattice=4,4,4,4` (dimension 3072) takes about 6 minutes and 2.9 GB. `selftest_eigen.jl` runs
it on three broken variants (κ off by 2% from a dropped factor 2 in
κ = 1/(2m₀ + 8), periodic time, and c_SW = 1.5612 instead of the value
asked for) and confirms each is caught: none of them changes
γ5-hermiticity or gauge invariance, so only the reference and the free
formula see them. About 2 minutes.

| Check (on a rough field unless stated) | What a failure means |
|---|---|
| every entry of `dirac_matrix` equals `FermionReference.jl`'s `dense_matrix` of `apply_dirac` (Wilson, clover) | κ, c_SW, boundary phase, or the order of the entries |
| all 12V eigenvalues equal the reference | the same, seen in the spectrum |
| Arpack `sigma=0.0` gives the nev eigenvalues of smallest \|λ\| | Arpack did not converge, or the wrong end of the spectrum |
| γ5 D γ5 = D†, and the spectrum is closed under λ → λ* | the adjoint structure is broken |
| the spectrum is unchanged by a random gauge transformation | a hop uses the wrong link |
| unit links: the spectrum equals 1 − 2κ Σ cos p ± 2iκ (Σ sin² p)^{1/2} | κ or the boundary phases, independently of the reference code |
| `EigenvalueMeasurement` and `eigensystem` (below) | what JuliaQCD's own functions do in the installed version |

What does not work (QCDMeasurements 1.0.2 with LatticeDiracOperators 1.1.6
and 1.1.8, LatticeMatrices 1.2.11, Gaugefields 1.1.13 and 1.1.16; checked
2026-12-02; `check_eigen.jl` records it again for the installed versions):

- `EigenvalueMeasurement(U; fermiontype="Wilson", κ, nev, which=:SM)` stops
  with a MethodError (`setindex!` or `getindex` of a `LatticeMatrix`) in
  `construct_sparsematrix` on the fields of `gauge_configuration` and
  `load_configuration!`, which every run folder uses. It works on the older
  field type (`Initialize_Gaugefields(N, 0, L...; condition="cold")` with
  the links copied in, as `check_eigen.jl` does), where its values are
  eigenvalues of D to 2e-14 but, with `which=:SM` and the default `ncv`
  (above), not always the smallest ones: on the 4⁴ field of the check one
  of the 10 was missed in one run, and Arpack stopped at its iteration
  limit in another (its start vector is random). The earlier check of 2026-11-11 (a cold 4⁴
  field) used that older type.
- There, `solver="exact"` returns the nev eigenvalues of smallest real part
  (the order of `eigen`), not of smallest |λ|, whatever `which` says; on the
  test field the two sets differ. `BoundaryCondition=[1,1,1,1]` gives the
  periodic spectrum on the older type; on the newer type a non-default
  value raises an ArgumentError.
- `fermiontype="WilsonClover"`: the constructor has no `cSW` keyword (the
  value inside would be 1.5612), and it stops in both field types. Use
  `dirac_matrix`.
- `eigensystem` (Sakurai–Sugiura) stops on the Wilson operator: on the
  newer field type at `zero(::WilsonFermion_4D_MPILattice)`, on the older one
  with "bicg is not converged. The residual is NaN". Its documentation
  covers `GeneralFermion` fields only; that path is not tested here. Its
  acceptance threshold is now the keyword `residual_tolerance` (default
  1e-8).

Points that remain:

- Which spectrum: D itself (complex; the smallest |λ| above),
  D†D (`Ds' * Ds`, Hermitian), or the Hermitian γ₅D (`G5 * Ds` with G5 as in
  `check_eigen.jl`). Only D is checked; the other two are built from the
  checked matrix. Ask.
- Cost: `dirac_matrix` applies D 12V times, so its cost grows like V²,
  and the LU factorization behind `sigma=0.0` fills in. Both were timed
  here only up to 4⁴ (`dirac_matrix` 3 to 4 seconds, `eigs` about a second).
  Time one configuration first, on a workstation. `eigvals(Matrix(Ds))` needs (12V)² complex numbers, 39 GB
  for 8⁴: tiny lattices only. Larger lattices need a matrix-free
  eigensolver, which is not tested here.
- Staggered: see "Staggered fermions" below (`staggered_dirac_matrix`
  with the same Arpack call; `EigenvalueMeasurement` stops there too).
- What to histogram: Re λ, |λ|, or the complex plane for D; λ for D†D.
  Ask. With `nev` modes from each configuration the histogram covers only
  the low end of the spectrum, up to a cutoff that changes from
  configuration to configuration; show only the range below the smallest
  cutoff, or say where it is truncated.
- A histogram or spectral density with errors is glue code: per-
  configuration counts after the thermalization cut of `monitor.jl`, and
  a binned jackknife over configurations, with the bin from `choose_bin`
  on the series with the longest τ_int (the counts in the lowest bins, or
  the plaquette). Write the data to `runs/NAME/measure/eigen_<label>/`.

## Staggered fermions (one-link, four dimensions)

Tested routes on a configuration: the one-link staggered operator of
LatticeDiracOperators (`"Dirac_operator" => "staggered"`), QCDMeasurements'
eight local staggered meson correlators and chiral condensate, and the
eigenvalues of D through `staggered_dirac_matrix`. There is no ensemble
script and no analysis script: the loop over checkpoints and the fits are
glue code (entry skill, "Requests outside what is tested here"), on links
that `check_staggered.jl` has tested. HISQ is not covered.

| Item | LatticeDiracOperators 1.1.8, LatticeMatrices 1.2.11, QCDMeasurements 1.0.2 |
|---|---|
| operator | D = m + ½ Σ_μ η_μ(x) [U_μ(x) χ(x+μ̂) − U_μ(x−μ̂)† χ(x−μ̂)]: the factor ½ is in the hops, the bare mass m is added as is (LatticeMatrices' `StaggeredDiracOperator4D`, "Bridge++ mass normalization"); D = m + D_KS with D_KS anti-Hermitian |
| phases | η_μ(x) = (−1)^{x₁+…+x_{μ−1}}, coordinates counted from 0 (η₁ = 1) |
| boundary phases | (1, 1, 1, −1). QCDMeasurements 1.0.2 creates the staggered field without phases, so `BoundaryCondition=[1,1,1,1]` stops with an ArgumentError, "Dirac boundarycondition (1, 1, 1, 1) does not match the fermion phases" (a limitation of QCDMeasurements, seen in the `bc_periodic` variant of `selftest_staggered.jl`, where these failures are expected) |
| ε-hermiticity | ε D ε = D†, ε(x) = (−1)^{x₁+x₂+x₃+x₄} |
| free spectrum | m ± i (Σ_μ sin² p_μ)^{1/2}, p_μ = (2πk + θ_μ)/L_μ, θ = π for antiperiodic; even extents only |
| meson channels | `M1_scalar` … `M8_vector_3` (SIMULATeQCD's measureHadrons): C(Δt, p) = Σ_x s(x − x₀) e^{−ip·(x−x₀)} Σ_{c,c₀} \|S(x,x₀)_{cc₀}\|² with the sign s = (−1)^{Σ_d mask_d (x_d − x₀_d)}; masks (x, y, z, t): M1 (1,1,1,0), M2 (0,0,0,0), M3 (0,1,1,0), M4 (1,0,1,0), M5 (1,1,0,0), M6 (1,0,0,0), M7 (0,1,0,0), M8 (0,0,1,0). `M2_pseudoscalar` is the Goldstone pion, Σ\|S\|² > 0. Staggered correlators in general also contain a parity partner that oscillates as (−1)^Δt; a fit must allow for it |
| chiral condensate | `ChiralCondensateMeasurement` returns (Nf/4) Re Σ_r r†D⁻¹r / (Nr V) with Nr Z4 noise vectors r: (Nf/4) Re tr D⁻¹ / V on average. The default is Nf = 2 (a factor 1/2) and mass = 0.1: always pass both, and ask whether the user wants the value per taste (Nf = 1), per staggered field (Nf = 4), or summed over Nf flavors |

Check first, with the user's mass:

```
julia --project=env $SKILLS/juliaqcd-measure/scripts/check_staggered.jl colors=3 lattice=4,4,4,6 mass=0.2
```

Every line must say PASS. About 40 seconds and 1.7 GB on one core for
SU(3) 4×4×4×6 (dimension 1152), compilation included. Extents must be
even. `selftest_staggered.jl` runs it on three broken variants (η₄ missing
x₃, the mass 2m from mixing the conventions m + D_KS and 2m + 2D_KS, and
periodic time) and confirms each is caught; about 3 minutes.

| Check (on a rough field unless stated) | What a failure means |
|---|---|
| staggered field round trip and boundary phases | the conversion used by the checks is broken, or the field does not carry the phases asked for |
| D χ and D† χ equal `FermionReference.jl` | mass normalization, factor ½, η, boundary phase, or the adjoint |
| (D + D†)/2 = m exactly | mass normalization (2m), or a Hermitian part in the hops |
| ε D ε = D† | the adjoint structure is broken |
| gauge covariance | a hop uses the wrong link |
| unit links: all eigenvalues = m ± i(Σ sin² p)^{1/2} | η, mass, or boundary phase, independently of the reference code |
| every entry of `staggered_dirac_matrix` and all eigenvalues = the reference | the same, in the matrix used for eigenvalues |
| Arpack `sigma=0.0` gives the nev smallest \|λ\| | Arpack did not converge, or the wrong end of the spectrum |
| M1–M8 at three momenta = the reference propagator and contraction (source away from the origin); the masks equal the table above | contraction, sign masks, source, momentum phase, or solver |
| Goldstone pion (M2) positive | Σ\|S\|² cannot be negative |
| unit links: M1–M8 = the contraction of a Fourier-sum propagator (no solver) | the same, independently of the reference solver |
| condensate with the same Z4 vectors (same global seed) = (Nf/4) Re Σ r†D⁻¹r/(Nr V) of the reference, for Nf = 4 and 2 | normalization (Nf/4, 1/V) or solver |
| condensate within 5σ of the exact (Nf/4) Re tr D⁻¹/V, σ from the off-diagonal D⁻¹ | the noise estimator is biased |
| `EigenvalueMeasurement` (below) | what QCDMeasurements does in the installed version |

Usage, after the includes of `check_staggered.jl` (`measure_common.jl`,
`fermion_common.jl`), on the links of a checkpoint:

```julia
m = staggered_meson_measurement(U; mass, momenta=[(0, 0, 0)], source=(1, 1, 1, 1))
C = get_value(measure(m, U))       # C[:M2_pseudoscalar][Δt + 1, momentum]
solver_residual(m)                 # worst true relative residual, about 1e-10
cc = ChiralCondensateMeasurement(U; fermiontype="Staggered", mass, Nf=4, Nr=20,
    eps_CG=1e-20, verbose_level=0)
pbp = get_value(measure(cc, U))    # Re tr D⁻¹ / V, estimated with 20 Z4 vectors
Ds = staggered_dirac_matrix(U; mass)                           # N V × N V, sparse
λ = QCDMeasurements.Arpack.eigs(Ds; nev=20, ncv=80, sigma=0.0)[1]   # the 20 smallest |λ|
```

All eigenvalues of D come in pairs m ± iλ (Re λ = m for every one), so
"smallest real part" orders nothing; use |λ| (shift-invert, as above) or
the eigenvalues of D†D = m² + λ².

What does not work (QCDMeasurements 1.0.2, LatticeDiracOperators 1.1.8,
LatticeMatrices 1.2.11, Gaugefields 1.1.16; checked 2026-12-02 by
`check_staggered.jl`, which records it again for the installed versions):

- `EigenvalueMeasurement(U; fermiontype="Staggered", mass, nev)` stops on
  the fields of `gauge_configuration` with a MethodError (`setindex!` of a
  `LatticeMatrix_standard`). On the older field type
  (`Initialize_Gaugefields(N, 0, L...)` with the links copied in) Arpack
  with the default `which=:SM` stopped at its iteration limit
  (`XYAUPD_Exception`) on the 4×4×4×6 test field, and `solver="exact"`
  with `nev` = N V gave all eigenvalues equal to the reference (5e-14).
  Use `staggered_dirac_matrix`.

Not tested: HISQ and smeared staggered valence quarks, staggered quarks on
stout or other smeared links, non-local (taste non-Goldstone) meson
operators and taste splittings, baryons, disconnected diagrams, the
condensate's noise on ensembles (only its normalization and bias are
checked), partially quenched valence masses, and the analysis of the
oscillating channels (fits with a (−1)^Δt term; the cosh effective mass of
`analyze_mesons.jl` does not apply to them). For an ensemble from
`juliaqcd-generate/scripts/hmc_staggered.jl`, the unitary point is the
`mass` of its `meta.toml` on the unsmeared links.

## Definitions and conventions

| Quantity | Definition used here |
|---|---|
| plaquette | `plaquette` in `history.csv`: Re tr P / N averaged over all sites and all d(d−1)/2 planes, 1 on a cold field; the same normalization as the PLAQUETTE of a NERSC header. At t = 0, `flow.csv` gives it as 1 − E_plaq/(2N × number of planes) |
| W(R,T) | R steps in each direction μ < d, T steps in the last direction d, averaged over sites and μ; Re tr / N, so 1 on a cold field. W(1,1) averages only the planes that contain the last direction, so it is not the plaquette above |
| a V(R) at T | log W(R,T)/W(R,T+1); the static potential is its limit at large T |
| Creutz ratio χ(R,T) | −log [W(R,T) W(R−1,T−1) / (W(R,T−1) W(R−1,T))]; approaches σa² at large R = T |
| flow | Lüscher's Wilson flow with his third-order Runge–Kutta integrator (arXiv:1006.4518); t is in units of a² |
| E, plaquette form | 2N × (number of planes) × (1 − plaquette) |
| E, clover form | −Σ_{μ<ν} tr F_μν², F = traceless anti-Hermitian part of the clover / 4 |
| t0 | t² ⟨E(t)⟩ = 0.3 (Lüscher); clover E is the main definition |
| w0 | t d/dt (t² ⟨E⟩) = 0.3 at t = w0² (BMW, arXiv:1203.4469) |
| Q | −(1/32π²) Σ_x ε_μνρσ tr F_μν F_ρσ with the clover F; `Q_improved` is the improved density of Alexandrou, Athenodorou, and Jansen, Phys. Rev. D 92 (2015) 125014 |

Conventions that change numbers without an error message:

- t0 and w0 come from the mean of E(t) over configurations, solved once
  (as in `QCDMeasurements.estimate_flow_scales`). Solving on each
  configuration and averaging the solutions gives a different number.
- The clover and plaquette forms of E give different t0 at finite lattice
  spacing. Quote which one, and compare like with like.
- t0 and w0 are four-dimensional definitions. In two and three dimensions
  `analyze_ensemble.jl` prints t²E only.
- The time direction of W(R,T) is the last lattice direction.
- `QCDMeasurements.WilsonLoopMeasurement` works in four dimensions only:
  in two and three dimensions its constructor throws, and its normalization
  assumes three spatial directions. This skill builds the loops from
  `Wilsonline` and `evaluate_gaugelinks!` instead, in any dimension.
- Errors of t0, w0, W, V, and the Creutz ratios are jackknife errors over
  bins of 4 τ_int consecutive configurations, with τ_int from the Γ method
  on t²E near t0 (or on W(1,1)). ⟨Q⟩ and ⟨Q²⟩ use the Γ method directly. The error of `estimate_flow_scales` is leave-one-out without
  bins and is too small for autocorrelated data: by a factor 0.34 in the
  self-test below, where τ_int ≈ 4.5.
- Q at the largest flow time is listed; it is close to integers only once
  √(8t) is several lattice spacings.

## What the checks test

`check_measure.jl` compares every JuliaQCD number with
`scripts/LatticeReference.jl`, an independent implementation on plain
arrays (Julia standard library only), on the same links:

| Check | What a failure means |
|---|---|
| links written to JuliaQCD come back unchanged | the file round trip used by the checks is broken; nothing else can be trusted |
| cold field: W = 1, P = 1, E = 0, Q = 0 | normalization |
| t = 0 equals the reference (plaquette, W(R,T), both E, Q) | normalization, loop shape, or sign |
| gauge invariance at t = 0 under a random gauge transformation | a loop that is not closed, or a wrong link in a path |
| flowed links equal the reference RK3 flow | flow normalization, step size, or integrator |
| E(t), Q(t) along the flow equal the reference | the same, in the measurement wrapper |
| gauge invariance along the flow | flow or measurement not gauge covariant |
| differences of E(t) shrink as ε³ | integrator order |
| the flow lowers the Wilson action monotonically | sign of the flow force |
| links stay in SU(N) after the flow | exponential map |
| t0 and w0 on a synthetic E(t): two implementations and the exact values agree | the analysis code |

`check_measure.jl` tests the measurements of this skill, not other code.
To check a measurement the user wrote, or one you wrote during the task,
give it and `LatticeReference.jl` the same links on a small lattice, as
`check_measure.jl` does, and compare the numbers; add the cold field and a
random gauge transformation. Report which comparison fails before changing
the code.

`selftest_measure.jl` runs the checks on three broken variants and
confirms each is caught: a Wilson loop with its last side missing (equals
1 on a cold field, so only the reference and gauge invariance see it), a
flow with step 2ε reported as ε (still a monotone third-order flow, so the
reference must see it), and a first-order integrator.
`selftest_analysis.jl` tests the jackknife, the potential, and the Creutz
ratios on synthetic data with known answers, including the bin choice on
autocorrelated data (binned error / true spread = 0.90, unbinned 0.34).

`check_area_law.jl` is an end-to-end check of generation and measurement
together. In two dimensions the Wilson action gives W(R,T) = u(β)^(RT)
exactly, with u the one-link expectation value, computed both from the
Bessel-determinant formula and by Haar Monte Carlo. Measured on 16×16 with
20000 trajectories: SU(2) at β = 4, all nine W(R,T) for R, T ≤ 3 within
1.4σ; SU(3) at β = 6, within 1.7σ. About 30 seconds each.
