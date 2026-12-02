# JuliaQCD v1 feature map

Checked against the default branches on 2026-11-06 (eigenvalue, I/O, and LatticeQCD compat entries against the installed source on 2026-11-07) (README, changes.md,
docstrings, source). On 2026-11-27 the changelogs and commits of the later
registered releases were read, and the entries they touch were checked in
their source (see "Changes after the versions checked"); entries they do
not touch were not checked again. Regenerate for each release; do not trust
this file for a newer version without checking.

## Versions

Julia 1.11 and 1.12 (the versions the packages are tested with).

| Package | Version checked | Latest registered (2026-11-27) | Lower bound for everything below |
|---|---|---|---|
| LatticeMatrices.jl | 1.2.9 | 1.2.11 | 1.2.8 |
| Wilsonloop.jl | 0.1.5 | 0.1.5 | 0.1.5 |
| Gaugefields.jl | 1.1.11 (NERSC I/O read in the 1.1.13 source) | 1.1.16 | 1.1.10 (learned link smearing since 1.1.7, NERSC I/O since 1.1.12, MILC I/O since 1.1.16) |
| LatticeDiracOperators.jl | 1.1.4 (RHMC checked again on 1.1.6) | 1.1.8 | 1.1.4 (smeared-link HMC since 1.1.3, generalized domain-wall even-odd since 1.1.4) |
| QCDMeasurements.jl | 1.0.1 (eigenvalues on 1.0.2) | 1.0.2 | 1.0.1 (local densities) |
| LatticeQCD.jl | 2.0.4 | 2.0.5 | 2.0 |

Use the latest registered versions. The scripts of these skills were last
run on Gaugefields 1.1.13, LatticeDiracOperators 1.1.6, QCDMeasurements
1.0.2, and LatticeMatrices 1.2.11 (`cost.md`); after an update, run
`check_hmc.jl` and, for fermions, `check_fermion.jl` again.

## Changes after the versions checked

From the packages' changelogs (LatticeQCD and QCDMeasurements from their
commits). These skills have not tested them.

- LatticeMatrices 1.2.10: a zero boundary phase is a hopping wall in both
  directions (Dirichlet in that direction). Nonzero phases, including
  non-unit ones, multiply a forward wrap by φ and a backward wrap by 1/φ.
- LatticeMatrices 1.2.11: the 3×3 Padé exponential no longer overflows to
  NaN for Float32 SU(3) fields, the cause of the Float32 stout NaN;
  Gaugefields 1.1.13 requires it.
- Gaugefields 1.1.14: legacy `calc_smearedU` / `apply_smearing_U` keep every
  returned layer independent of the temporary pool (a later forward call
  overwrote one-layer stout results before).
- Gaugefields 1.1.15: the SU(2) Kennedy–Pendleton heat bath now normalizes
  the new link, restoring unit determinant (for ordinary staples the
  difference was at rounding level). Zero or singular staples raise an
  error instead of a silent result. Fixed-seed SU(2) and SU(3) heat-bath
  chains differ from earlier versions bit by bit.
- Gaugefields 1.1.16: MILC version 5 SU(3) I/O (`format=:milc`), marked
  experimental by its authors (each load and save warns).
- LatticeDiracOperators 1.1.5: RHMC tables and AlgRemez on macOS corrected
  (above); `Initialize_pseudofermion_fields(U[1], "Wilson";
  boundarycondition=...)` passes the keyword to the field (read in the
  1.1.8 source), and a Wilson or clover operator whose `"boundarycondition"`
  differs from the field's phases raises an error instead of using the
  field's phases silently. Phases are limited to 0 and ±1 at this level.
- LatticeDiracOperators 1.1.6: Wilson and clover actions can be evaluated
  with `method_CG="cg"` (through D†D); before, this stopped with an error.
- LatticeDiracOperators 1.1.8: the Wilson and clover force with a `factor`
  other than 1 in the operator parameters was wrong before (it scaled as
  factor⁻³ instead of factor⁻²); with the default factor = 1 it was right.
  RHMC honors custom spectral bounds (the stored tables cover only
  [0.0004, 64]; other ranges are generated with AlgRemez), and the shifted
  CG checks the true residual of every shift.
- QCDMeasurements 1.0.2: Wilson measurements pass their
  `BoundaryCondition` to the fermion fields, including zero-phase walls.
- LatticeQCD 2.0.5: fixes to measurement scheduling, TOML validation, and
  the wizard's flow settings.

LatticeQCD.jl 1.3 and earlier need Gaugefields 0.7 or older (before v1);
LatticeQCD 2.0 needs Gaugefields 1.1.4 or later, LatticeDiracOperators
1.1.2 or later, and QCDMeasurements 1. An environment that resolves to
LatticeQCD 1.x is a pre-v1 environment: errors from inside `run_wizard()` or
`run_LQCD` there are version problems, not bugs in the user's input. Check
with `Pkg.status()` and create a fresh environment with LatticeQCD 2.

VisualizingLQCD.jl 0.1.0 (registered, Julia 1.11 or later) requires
Gaugefields 1.1 and shares an environment with the v1 packages; it reads
the JLD2 and ILDG files that v1 writes (`juliaqcd-visualize`). Version
0.0.1 required Gaugefields 0.5 and could not.

## Packages

Higher packages depend on lower ones.

- **LatticeMatrices.jl**: real or complex matrices on a lattice of any
  dimension. MPI domain decomposition and JACC run the same code on CPU and
  NVIDIA, AMD, and Intel GPUs; multi-GPU runs are marked experimental.
  `normalize_matrix!` projects each site onto SU(N) (onto SO(N) for real
  element types). ComplexF32 support, device-direct MPI (CUDA, ROCm),
  decomposition-independent random streams.
- **Wilsonloop.jl**: Wilson loops and lines defined symbolically, for any
  number of colors and dimensions; staples (`make_staple`) and derivatives
  (`derive_U`). No adjoint-representation links.
- **Gaugefields.jl**: `gauge_configuration` for SU(Nc) in 2, 3, 4 dimensions
  with any action built from Wilson loops. U(1) is documented in 2
  dimensions only.
  - Heat bath and overrelaxation (`heatbath_updater`, Nc ≥ 2).
  - HMC molecular dynamics: `md_driver`, `md_trajectory!`; integrators QPQ,
    PQP, Sexton–Weingarten, or user-defined.
  - Momentum normalization: default p²/2; Grid/Bridge++ with
    `momentum_denominator=2` and Gaussian width √2.
  - Gradient flow (`gradient_flow`, `flow!`), also for general actions.
  - Smearing: APE, stout, HYP, HEX, nHYP (4D, LatticeMatrices path). APE
    and HYP in HMC need `projection=:polar`.
  - Gauge fixing: Landau and Coulomb in 4D (`gaugefixing!`).
  - Z(Nc) 2-form gauge fields ('t Hooft flux) and twisted boundary
    conditions (4D); dynamical B field for SU(N)/Z(N).
  - I/O: `save_configuration(file, U; format)` and
    `load_configuration!(U, file; format)` with `format=:jld2` (default),
    `:ildg` (32 and 64 bit), `:bridge` (Bridge++ text), or `:nersc`
    (Gaugefields 1.1.12 or later; 4D SU(3) only; two-row or full matrices,
    32 or 64 bit, either byte order; the header's checksum, plaquette, and
    link trace are checked on reading), or `:milc` (Gaugefields 1.1.16 or
    later; MILC version 5, SU(3); checksums checked on reading; experimental,
    with a warning on each load and save; not tested here). The allocating
    `load_configuration(file; format)` takes `:jld2` or `:nersc` (and
    `:milc` from 1.1.16). JLD2 can be read back with a different process
    grid, device, or precision. No openQCD format.
  - Enzyme automatic differentiation; learned link smearing (L-CNN, `LExp`).
  - Instanton initial configurations (SU(2) and embedded in SU(N)).
- **LatticeDiracOperators.jl**: Wilson, Wilson–clover, staggered, HISQ,
  Shamir and Möbius domain wall, generalized domain wall.
  - Even-odd preconditioning on the standard path: generalized domain wall
    (`"evenodd"=>true`).
  - Pseudofermions and dynamical-fermion HMC, also with smeared links
    (`SmearedFermiAction`, `NHYPSmearedFermiAction`).
  - RHMC (AlgRemez_jll) for staggered and HISQ. In LatticeDiracOperators
    1.1.5 and earlier (found on 1.1.4) the stored rational approximations
    for Nf = 1 are wrong (the force misses a finite difference by about
    18%), some orders stop with an error, and computing a new table can
    fail on macOS: use 1.1.6 or later. On 1.1.6 the regression tests for
    these passed (reported on 2026-11-10: the stored tables, new tables
    from AlgRemez on macOS, and the Nf = 1 and 2 forces against finite
    differences). 1.1.8 adds custom spectral bounds and true-residual
    checks in the shifted CG; use 1.1.8 or later. One-link staggered
    HMC on 1.1.8 (Nf = 4, and Nf = 2 and 1 by RHMC through
    `FermiAction(D, Dict("Nf" => nf))`) is tested by `juliaqcd-generate`
    (`check_hmc_staggered.jl`, 2026-12-02): heat bath, action, and force
    against a dense reference and a finite difference, the stored tables on
    the spectrum (15 poles: 1.5e-9; MD, 10 poles: 2.2e-6 at m = 0.1), ΔH
    ∝ δτ². The tables cover [0.0004, 64] only (m ≥ 0.02); HISQ RHMC is not
    tested. RHMC actions and forces exist for staggered and HISQ only; for Wilson-type fermions the parts
    (`RHMC` tables, AlgRemez `calc_coefficients`, `shiftedcg`) are there,
    and the action and force must be written. Untested here: before any
    use, compare the RHMC force with a finite difference on a small lattice.
  - Solvers: CG, BiCG, BiCGStab, multishift CG.
  - Eigenvalues by the Sakurai–Sugiura method (`eigensystem`). On the
    Wilson operator it stops in 1.1.6 and 1.1.8 (checked 2026-12-02 by
    `check_eigen.jl`): on the fields of `gauge_configuration` at
    `zero(::WilsonFermion_4D_MPILattice)`, on the older field type with
    "bicg is not converged. The residual is NaN". Its documentation covers
    `GeneralFermion` fields (enabled in 1.1.5); that path is not tested
    here. The acceptance threshold is the keyword `residual_tolerance`
    (default 1e-8) since 1.1.6.
  - `GeneralFermionAction` for a user-defined operator (force by Enzyme),
    four dimensions only.
  - Standard path: 4D, and 5D for domain wall.
- **QCDMeasurements.jl**: plaquette, Polyakov loop, Wilson loops, t₀ and w₀,
  topological charge (including improved definitions), topological and
  action densities, gluon correlators. Fermionic measurements by operator:

  | Measurement | Operators |
  |---|---|
  | Pion and meson correlators | Wilson, clover, staggered. Staggered: the eight local channels M1–M8 (sign masks), tested against a reference by `check_staggered.jl` (1.0.2, 2026-12-02); default boundary phases only |
  | PCAC mass | Wilson, clover |
  | Residual mass | domain wall (Shamir) |
  | Chiral condensate | Wilson, staggered. Staggered: (Nf/4) Re Σ r†D⁻¹r/(Nr V) with Z4 noise, default Nf = 2 and mass 0.1; tested against the reference with the same noise (`check_staggered.jl`) |
  | Eigenvalues of D (`EigenvalueMeasurement`) | Wilson and staggered (`fermiontype="Staggered", mass`), Arpack on the sparse matrix. On the fields of `gauge_configuration` and `load_configuration!` it stops with a MethodError in `construct_sparsematrix` (1.0.2 with LatticeDiracOperators 1.1.6 and 1.1.8, checked 2026-12-02); Wilson works on the older field type `Initialize_Gaugefields(N, 0, L...)`. Staggered stops the same way on the v1 fields (MethodError, `setindex!`); on the older type `which=:SM` stopped at the Arpack iteration limit and `solver="exact"` was right (checked 2026-12-02). `juliaqcd-measure` uses `dirac_matrix` (Wilson, clover; `check_eigen.jl`) and `staggered_dirac_matrix` (`check_staggered.jl`) with Arpack instead |
  | Eigenvalues of M†M (`MdagMSpectrumMeasurement`) | Wilson; others not checked |

  `EigenvalueMeasurement(U; fermiontype="Wilson", κ=1, r=1, nev=10,
  which=:SM, isDdagD=false, solver="Arpack", BoundaryCondition=nothing)`
  (QCDMeasurements 1.0.1): `measure` builds D as a sparse matrix and calls
  Arpack `eigs(D; nev, which)`, or `eigs(D†D)` with `isDdagD=true`;
  `solver="exact"` diagonalizes the dense matrix and returns the nev
  eigenvalues of smallest real part, whatever `which` says. The default
  κ = 1 is not a physical choice: always pass κ. `which=:SM` with the
  default `ncv` can miss some of the smallest |λ| without a warning (4 of 6
  rough 4⁴ fields, 2026-12-02); shift-invert (`sigma=0.0`) did not.
  `fermiontype="WilsonClover"` has no `cSW` keyword (1.5612 inside) and
  stops in both field types.

  Dimension limits, checked with QCDMeasurements 1.0.1:
  `WilsonLoopMeasurement` works in 4D only (in 2D and 3D its constructor
  throws, and its normalization assumes three spatial directions);
  `GradientFlowScaleMeasurement` and the topological charge are 4D only.
  `estimate_flow_scales` gives leave-one-out jackknife errors without
  binning, too small for autocorrelated configurations.
  `juliaqcd-measure` covers Wilson loops and the flow energy density in any
  dimension, with binned errors.

- **LatticeQCD.jl**: wraps Wilsonloop, Gaugefields, LatticeDiracOperators,
  and QCDMeasurements. Interactive setup with `run_wizard()`. 4D only.
  Domain wall (Shamir, Möbius) is experimental. SLHMC and measurement-only
  runs.

## Not available

State these plainly; do not invent APIs for them.

- Gauge groups other than SU(Nc) and U(1): no SO(N), Sp(2N), G₂. See
  `juliaqcd-extend`.
- Overlap (Neuberger) fermions: no overlap operator in JuliaQCD v1, and
  none in this plugin. `juliaqcd-extend` ("Overlap fermions") lists the
  JuliaQCD parts to build one from and has checks for the result
  (`check_overlap.jl`, against a dense reference on a tiny lattice).
- QCDMeasurements eigenvalue measurement for operators other than Wilson
  and staggered (the Hermitian γ₅D, domain wall): not available. For
  Wilson-type operators, γ₅D and D†D can be built from the tested
  `dirac_matrix` of `juliaqcd-measure`; `eigensystem` stops on the Wilson
  operator (above).
- Readers for openQCD configurations, NERSC before Gaugefields 1.1.12, and
  MILC before 1.1.16. Convert them to ILDG with another tool, or ask the
  JuliaQCD developers.
- Wilson fermion boundary phases through `Initialize_pseudofermion_fields`
  in LatticeDiracOperators 1.1.4: its `boundarycondition` keyword is
  dropped silently (always (1, 1, 1, −1)), and the operator's
  `"boundarycondition"` parameter is not used; the phases stored in the
  field act. Fixed in 1.1.5 (above). `MesonCorrelatorMeasurement` in
  QCDMeasurements 1.0.1 accepts only the default phases; 1.0.2 passes them
  on (not checked here). See `juliaqcd-measure/references/mesons.md`.
- Boundary phases other than 0 and ±1, and a chemical potential, in
  LatticeDiracOperators: not available. LatticeMatrices itself accepts
  non-unit phases (above). A chemical potential is added by the user, for
  example as a time-direction correction to the standard operator.
- U(1) outside 2 dimensions is not documented (the code does not forbid
  4D, and tests use it). Heat bath and overrelaxation need Nc ≥ 2.
- A public random gauge transformation.
- Multi-GPU runs are experimental.
