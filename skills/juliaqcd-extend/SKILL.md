---
name: juliaqcd-extend
description: "Develop new features on top of JuliaQCD: a new gauge group (including real and pseudo-real groups such as SO(N), Sp(2N), G2), a new action, smearing, Dirac operator, propagator, or flow, the method of a paper, or a change of group (for example U(1) to SU(N)), of dimension, or of the fermion representation (adjoint, two-index). Use when the request goes beyond what JuliaQCD v1 or the tested scripts provide (for example an action with other loop shapes, or an improved action with dynamical fermions), and for questions about a gauge group itself (is a representation real, complex, or pseudo-real; generators; center), which it answers numerically. Also use it to check HMC, force, or operator code written by the user or by you during a task (for example a ΔH that does not shrink with the step size). Reuse existing parts, keep the extension portable, and write tests."
---

# juliaqcd-extend

Status: the gauge-group part is written and tested. Pure-gauge HMC with
the Iwasaki, Symanzik, and DBW2 actions is tested in `juliaqcd-generate`.
For other actions, smearing, operators, and flows there is a procedure and
a list of required tests below, but no tested script yet.

## Before writing code

Show the user a table: which existing JuliaQCD parts will be combined, how,
and what is missing. Write new code only for the missing rows. A part that
JuliaQCD already has (a solver, a field type, an integrator, the gauge
action from Wilson loops, the gradient flow, a file reader) is used as it
is, not rewritten. The plain-array implementations of this plugin
(`FermionReference.jl`, `LatticeReference.jl`, `scripts/GaugeGroups.jl`)
belong in the tests only; the new part itself is built on JuliaQCD (for an
operator, on its Wilson operator and fields from LatticeDiracOperators).
When the request comes from a paper, take the parts
from its equations and cite the equation numbers.

Build the missing parts as a separate package that depends on JuliaQCD,
in the user's project folder, before considering a patch to JuliaQCD
itself. Keep them compatible with JuliaQCD so that its other parts work
on them: use its field types, add new groups, operators, and actions as
new types with multiple dispatch (not by branching on strings), follow the
calling conventions of the package being extended (`mul!` for an
operator, its constructors and keyword names), write loops over sites with
JACC (not CUDA alone), and do not change public APIs. Read
`references/development.md` for the package layout, compat, internals,
tests in CI, comparisons with another code, and mistakes agents made.

## Tests for a new part

Write them in the package's `test/` folder, run them on a small lattice
(2⁴ to 4⁴, or the 2D and 3D analogues) before any production use, and
make each one check the new code against something independent of it:

- An implementation with plain arrays or a dense matrix of the whole
  operator, compared entry by entry (as `check_fermion.jl` in
  `juliaqcd-measure` compares Wilson and clover with
  `FermionReference.jl`).
- Symmetries: gauge covariance under a random gauge transformation,
  γ₅-hermiticity or the antisymmetry the operator must have, translation
  invariance, the boundary conditions.
- Known limits: free field (cold configuration) against the analytic
  spectrum, strong coupling, a published number the user names.
- For anything in molecular dynamics: the force against a finite
  difference of the action, reversibility, rms ΔH ∝ δτ², and
  ⟨exp(−ΔH)⟩ = 1, as `check_hmc.jl` does for the Wilson action.
- For a solver or eigenvalue result: the residual computed independently,
  and a dense diagonalization on the smallest lattice.
- A deliberately broken version (a wrong sign, a dropped term, a wrong
  boundary phase) that the tests must catch, as the `selftest_*.jl`
  scripts here do.

Report which tests passed, with their tolerances, and call the result
unverified by this skill set.

## Checking the user's code or your own

When an HMC, force, or operator misbehaves (for example ΔH does not
shrink as the step size goes down), whether the user wrote it or you wrote
it during the task, do not answer from general knowledge alone and do not
keep changing the code by guesswork. Apply the tests above to the code, in this order, on
the smallest lattice: the trajectory length held fixed while the step size
changes; the force against a central finite difference of the action on a
few links and all generators; reversibility (forward, flip the momenta,
forward again, to rounding); rms ΔH ∝ δτ² and ⟨exp(−ΔH)⟩ = 1.
`check_hmc.jl` in `juliaqcd-generate` shows each test on the Wilson
action and is the model; `scripts/GaugeGroups.jl` gives exact
exponentials and projections to compare with. Name both in the reply, so
the user can copy the tests. For the user's code, ask for the code and the
output before naming a cause. Report which test fails.

## Gauge groups

JuliaQCD v1 provides SU(Nc) and U(1) only. For any other group, or before
changing the group of existing code, read `references/groups.md`. It explains
the three kinds of representation (complex, real, pseudo-real), what each
changes in the physics and in the code, and pitfalls that have produced wrong
answers.

`scripts/GaugeGroups.jl` is a reference implementation of SU(N), SO(N),
Sp(2N), and G₂ that uses only the Julia standard library. It is the oracle
for testing production code, not production code.

Run the checks:

```
julia scripts/check_group.jl SU 3     # or SO 5, Sp 4, G2, all
julia scripts/selftest.jl             # all groups pass, broken groups fail
```

Each check prints PASS or FAIL, and the exit code is nonzero on failure. The
checks cover the generators (count, normalization, closure), the exponential
map, membership, projection (idempotent, nearest, stable), the invariant
bilinear forms, and Haar random elements, including the Frobenius–Schur
indicator. The scripts need only the Julia standard library (no
`--project`). One group takes 10 to 20 seconds and under 1 GB of memory;
the full self-test takes about a minute. Run from the skill folder, or give
the full path to the script.

To answer "is this group complex, real, or pseudo-real?", report the
measured values, not only PASS: PASS says the result agrees with the kind
the code declares. The line "invariant bilinear forms" is exact (none,
one symmetric, or one antisymmetric form, from the Lie algebra alone), and
the line "Haar: E[tr U^2]" gives the measured indicator with its error.

To add a group, follow "Adding a group" in `references/groups.md`. For
SO(N), first settle which theory the user means (lattice SO(N), SU(N)/Z_N,
or a fermion representation); `references/groups.md` lists the options.

Whether Wilsonloop, the Gaugefields HMC parts, and the QCDMeasurements
normalizations accept real element types is not documented. Test each part
on a small lattice with the reference implementation before putting it in
the table of reusable parts.

When nothing in JuliaQCD can generate the configurations yet (no SO(N)
update exists), the common workflow stops after the settings table and the
plan: present the table of parts, the missing pieces, and the tests the
new code must pass, and ask the user before writing the package.

## Fermions in another representation

JuliaQCD v1 has fermions in the defining representation only (code map,
`juliaqcd/references/code-map/LatticeDiracOperators.md`, "Fermion in
another representation"; the adjoint code under `deprecated/` is pre-v1, do
not use it). Build the representation as a map of links, so that the
operator, the action, and the force machinery of JuliaQCD are reused:

1. Settle the theory first: the representation (adjoint, two-index
   symmetric or antisymmetric, other), Dirac or Majorana fermions, Nf, and
   whether the representation is complex, real, or pseudo-real
   (`check_group.jl` and `references/groups.md`; for a real representation
   the fermion determinant may be replaced by a Pfaffian, and the sign
   question has to be answered before any algorithm is chosen).
2. Write the map R(U) from defining links to representation links as a
   link-to-link layer, in the user's package (for the adjoint,
   R(U)^{ab} = 2 tr(T^a U T^b U†) with tr(T^a T^b) = δ^{ab}/2, a real
   matrix of size N² − 1). Treat it like a smearing: forward map and a
   pullback of the force to the defining links, following
   `SmearedFermiAction` (LatticeDiracOperators,
   `src/action/NHYPSmearedFermiAction.jl`).
3. Test the map alone before any fermion code, on random SU(N) matrices:
   homomorphism R(UV) = R(U)R(V); R(U†) = R(U)†; R(U) unitary (orthogonal
   for a real representation) of the expected dimension; the character
   (adjoint: tr R(U) = |tr U|² − 1); the center (the adjoint is invariant
   under U → zU, z ∈ Z_N); and the pullback against a finite difference of
   a scalar function of R(U).
4. Build the Wilson operator on the representation links: create the
   fermion field with the representation dimension as the number of colors
   and pass R(U) as the links (the v1 operator takes the links as given).
   Test it as `check_fermion.jl` tests the defining one: against a dense
   matrix built from the reference operator on R(U); γ₅-hermiticity; gauge
   covariance with R(g) acting on the fermion; the free field (R(1) = 1).
5. Then the action and HMC: the force on the defining links against a
   finite difference of S_F, and the checks of `check_hmc_wilson.jl`
   (heat bath, reversibility, rms ΔH ∝ δτ², ⟨exp(−ΔH)⟩ = 1), which can be
   run on the user's action through the same MD interface.

Present the parts table (step 1 of "Before writing code") with these rows,
and build nothing before the user has answered step 1. Report the results
as unverified by this skill set.

## Overlap fermions (not in JuliaQCD v1)

JuliaQCD v1 has no overlap operator. This skill set has no overlap
operator either: it has checks for one that the user (or you, at the
user's request) builds in the user's package from JuliaQCD parts.
`scripts/check_overlap.jl` compares the new operator with a dense
reference, `scripts/OverlapReference.jl` (exact matrix sign function of
the Wilson kernel by diagonalization), on a tiny lattice.

Settle these with the user and record them in the package and in the
metadata of every result:

- Kernel: H_W = γ₅ D_W(−M₀), the LatticeDiracOperators Wilson operator
  with κ = 1/(8 − 2M₀) (r = 1, D_W = D_κ/(2κ)), 0 < M₀ < 2, thin or
  smeared links, boundary phases (1, 1, 1, −1).
- Normalization: D_ov = ρ (1 + γ₅ ε(H_W)) with ρ = M₀, the convention of
  the check (Ginsparg–Wilson γ₅D + Dγ₅ = (1/ρ) Dγ₅D, spectrum on
  |λ − ρ| = ρ). A code that writes D = 1 + γ₅ε multiplies by M₀ in the
  adapter below.
- Mass term: D(m) = (1 − m/(2ρ)) D_ov + m.
- γ matrices: the chiral basis of LatticeDiracOperators, γ₅ =
  diag(−1, −1, 1, 1); the sign of the index n₋ − n₊ depends on it.
- The sign function: rational (Zolotarev or Remez) or polynomial, its
  order, the interval [λ_lo, λ_hi] of |λ(H_W)| it covers and how that is
  found, and whether low modes of H_W are projected out.

Parts (LatticeDiracOperators 1.1.8; `DO = LatticeDiracOperators.Dirac_operators`):

| Part | JuliaQCD | Status |
|---|---|---|
| Wilson kernel D_κ | `Dirac_operator(U, x, params)` with `"Dirac_operator" => "Wilson"`, `mul!` | reuse |
| H_W² = D_κ†D_κ/(2κ)² | `DdagD_operator(U, x, params)` | reuse |
| γ₅ on a v1 fermion field | `DO.mul_1plusγ5x!(y, x)` minus `DO.mul_1minusγ5x!(z, x)`: these two apply (1 ± γ₅)/2, not 1 ± γ₅ (unlike `mul_1plusγμx!` for μ = 1…4), and the source of 1.1.8 has no method of `apply_γ5!` for v1 fields | reuse, with care |
| (H² + β_i)⁻¹ ψ for all poles | `DO.shiftedcg(sols, β, DdagD, x; eps, maxsteps)`; `eps` bounds the squared absolute residual | reuse |
| rational approximation of y^(−1/2) | `LatticeDiracOperators.Rhmc.RHMC(-1, 2; n, lambda_low, lambda_high, precision=60)` (AlgRemez); on the ranges used here it stopped from order 14 with the default precision 42, and from order 22 with 60 | reuse |
| spectral bounds | upper: ‖D_κ‖ ≤ 1 + 8κ; lower: no estimator in LatticeDiracOperators 1.1.8 (inverse iteration with `DO.cg`, or Arpack on `dirac_matrix` of `juliaqcd-measure` on small lattices) | new |
| ε(H) ψ = H r(H²) ψ, D(m) | | new |
| low-mode projection, force and HMC | | new, not covered by the checks |

The file given as `impl=` defines `overlap_operator(U; M0, mass)` (set up
D(m) on a JuliaQCD gauge field from `gauge_configuration`) and
`overlap_apply(op, ψ)` (D(m) ψ on an array ψ[c, α, x, y, z, t], the
interior of an LDO fermion field), and may define
`overlap_sign_function(op)`, returning `(f=…, lo=…, hi=…, order=…)`: the
scalar function the code applies to an eigenvalue λ of H_W in the
normalization above, and the interval of |λ| it is built for. The check
loads Gaugefields, LatticeDiracOperators, and the helpers of
`juliaqcd-measure/scripts/fermion_common.jl` first, so an operator with
`mul!` on LDO fields is adapted in one line:
`overlap_apply(op, ψ) = (set_fermion!(op.x, ψ); mul!(op.y, op.D, op.x); get_fermion(op.y))`.

```
julia --project=ENV scripts/check_overlap.jl impl=<file.jl>   # colors=3 lattice=2,2,2,4 m0=1.0 mass=0.1 tol=1e-8
julia --project=ENV scripts/selftest_overlap.jl              # in the repository only
```

On a rough SU(3) field (2×2×2×4, dimension 384) it checks: the accuracy
of `f` on every eigenvalue of H_W, max |f(λ) − sign λ| ≤ tol, with the
smallest and largest |λ| printed against [lo, hi]; D ψ and D(m) ψ against
the reference; γ₅-hermiticity, the Ginsparg–Wilson relation, and the
eigenvalues (on the circle and equal to the reference's), all from the
dense matrix of the implementation; gauge covariance. On the instanton
initial configuration of Gaugefields (`Oneinstanton_SUN_embedded`, 4⁴) the
reference has one zero mode, with γ₅ = −1 (index n₋ − n₊ = 1 at M₀ = 1),
and the implementation must annihilate it. The clover charge of this
unsmoothed field is 0.49 and the instanton disappears under the flow on
4⁴, so the index is compared with the reference, not with Q. The
operator checks use 10 × tol relative to ‖D‖; the Ginsparg–Wilson
violation of an operator built from an approximate sign f is
ρ γ₅ (1 − f(H_W)²), so it measures the approximation error directly.

What the self-test shows about the checks (the broken variants are test
fixtures in the repository, `tests/fixtures/overlap`, with the correct
example they are compared to; neither is a feature of the skills): a
kernel with +M₀ instead of −M₀ still satisfies γ₅-hermiticity,
Ginsparg–Wilson, and the circle, and is caught by the comparisons with
the reference, by the instanton's zero mode, and by the accuracy check
(its sign function is built for another spectrum); a kernel without γ₅
(ε(D_W)) gives eigenvalues 0 and 2ρ, on the circle, and is caught by
γ₅-hermiticity, Ginsparg–Wilson, and the reference; a rational
approximation of order 4 is caught by the accuracy check,
Ginsparg–Wilson, the eigenvalues, and the reference, not by
γ₅-hermiticity; D_ov + m instead of (1 − m/2ρ) D_ov + m is caught only
by the massive comparison. So Ginsparg–Wilson alone does not validate an
overlap code.

Cost with the example implementation (one core of an Apple M4,
LatticeDiracOperators 1.1.8): the check takes about 3.5 minutes and
2.5 GB, mostly the 384 applications of D for the dense matrix (0.3 s
each) and the dense reference on the 4⁴ SU(3) instanton (about 20 s);
the self-test, which runs it five times, about 12 minutes. The reference
stores several dense matrices: 4⁴ SU(3) (dimension 3072) is the largest
size it is meant for.

Not tested: lattices larger than 4⁴ (compare there with a run of the same
code on the small lattice, or with another code); the free-field
spectrum; ρ ≠ M₀; smeared kernels; low-mode projection and deflation;
spectral bounds on large lattices; even-odd, GPU, MPI; and anything in
molecular dynamics with overlap fermions (force, the jump of the action
when an eigenvalue of H_W crosses zero). Report results as unverified by
this skill set.

## Another gauge action (Iwasaki, Symanzik, DBW2)

Pure-gauge HMC with a plaquette + rectangle action is written and tested
in `juliaqcd-generate`: `hmc_puregauge.jl action=iwasaki|symanzik|dbw2`,
or `action=rectangle c1=<value>`, checked by `check_hmc_improved.jl` (see
that skill, "Improved gauge actions"). Use it; do not build the action
again. The normalization is
S = β Σ [c0 Σ_P (1 − Re tr P / N) + c1 Σ_R (1 − Re tr R / N)] with
c0 = 1 − 8 c1 and R over both orientations of the rectangle; the
coefficients and their sources are in `juliaqcd-generate/scripts/common.jl`.
Settle with the user which c1 (and which paper) they follow, since
some papers use another value or another normalization (DBW2: −1.4088 or
−1.4069). The β of an improved action is not comparable with a Wilson β.

What is not covered there, and the procedure for it here:

- Other loops (chair, three-dimensional loops, a 2 × 2 loop): build them
  as `improved_action` in `juliaqcd-generate/scripts/common.jl` does,
  with `make_loops_fromname` or hand-built `Wilsonline`s, each appended
  with its adjoint and pushed at half its coefficient. Test the action
  value against a plain-array implementation, as `check_hmc_improved.jl`
  does with `LatticeReference.jl` (add the loop there), then the HMC tests
  of that script, and compare ⟨P⟩ with an independent sampler
  (`metropolis_sweep!` in `LatticeReference.jl` takes the staple of the
  action; extend it).
- An improved gauge action with dynamical fermions (`hmc_wilson.jl` has
  the Wilson gauge action only): replace its gauge action by
  `improved_action` in a copy (glue code, after the user agrees), and
  repeat `check_hmc_wilson.jl`'s tests on the copy, plus the c1 = 0 test
  of `check_hmc_improved.jl` against the original. Report the result as
  unverified by this skill set.
- GPU or MPI: loops longer than one link need a halo of width 2
  (`juliaqcd/references/debugging.md`); the tested scripts run one CPU
  process with the default halo.

## Planned

- Lattice-level tests: gauge invariance under random gauge transformations,
  analytic force against finite differences and Enzyme, HMC reversibility,
  ΔH scaling with the step size squared, ⟨exp(−ΔH)⟩ = 1, known values (free
  field, strong coupling, published plaquettes), agreement between serial,
  threaded, GPU, and two-rank MPI runs with the same seed, regression.
- Heat bath for groups other than SU(N), with the ergodicity check on the
  subgroups.
- New actions through Wilsonloop, new flows through the existing flow
  interface, new smearings through the common iterative smearing API.
