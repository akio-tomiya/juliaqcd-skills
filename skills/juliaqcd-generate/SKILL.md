---
name: juliaqcd-generate
description: "Generate gauge configurations with JuliaQCD (pure-gauge HMC with the Wilson, Iwasaki, tree-level Symanzik, or DBW2 action for SU(N) in 2, 3, or 4 dimensions, HMC with Nf = 2 Wilson or Wilson-clover fermions in 4 dimensions, optionally on stout-smeared links, and HMC with one-link staggered fermions in 4 dimensions, Nf = 4 or, by RHMC with the rooted determinant, Nf = 2 or 1) and monitor their quality: thermalization, acceptance, <exp(-dH)>, autocorrelation time by the Gamma method, topology freezing. Use when the user wants an ensemble, asks whether a run is healthy, asks how long a run will take or how much memory it needs (an estimate from measured timings at once, then a short timed trial; not from general knowledge), or wants checkpoints and restarts. Also use it unasked when HMC code you wrote yourself during a task misbehaves: ΔH that does not shrink as δτ², a trajectory that is not reversible, <exp(-dH)> away from 1, or a plaquette off its known value."
---

# juliaqcd-generate

Status: pure-gauge HMC (SU(N), 2 to 4 dimensions) with the Wilson
plaquette action or a plaquette + rectangle action (Iwasaki, tree-level
Symanzik, DBW2, or a given c1; see "Improved gauge actions"), and HMC
with two flavors of Wilson or Wilson–clover fermions, optionally on stout
links (four dimensions, see "Dynamical Wilson and clover fermions"), and
HMC with one-link staggered fermions, Nf = 4 or by RHMC Nf = 2 and 1 (four
dimensions, see "Dynamical staggered fermions") are written and tested.
Other fermions (HISQ and smeared staggered, domain wall, odd Nf of
Wilson type), heat bath runs, improved gauge actions with dynamical fermions, and other
gauge actions (more loop shapes) are not written. For those see
`juliaqcd-extend`; for other fermions, LatticeQCD.jl (see the entry skill,
"Requests outside what is tested here").

Paths: `env` and `runs/` are in the user's project folder and `$SKILLS` is
the plugin's `skills` folder (entry skill, "Where files go").

## Workflow

1. Fill in the settings table. Group, dimension, lattice, β, and the
   number of trajectories come from the user; ask for any that is missing,
   and do not guess them (`hmc_puregauge.jl` stops if one is absent). Ask
   whether the number includes thermalization. The gauge action comes
   from the user too: Wilson (the default of `hmc_puregauge.jl`) or
   `action=iwasaki|symanzik|dbw2` (see "Improved gauge actions"). Write it
   in the table with c1, and never carry a β from one action to another.
   Trajectory
   length (default 1), steps, seed, start (default cold), and the length of
   a short cost-measurement trial (about 100 trajectories) may be defaults,
   marked as such; the production length is the user's. Boundary
   conditions are periodic: `hmc_puregauge.jl` has no other option, so
   say so in the table. The checks in step 3 do not need the production β
   and can run while waiting for the answer.
2. Set up an environment once, in the project folder, and keep its
   Manifest.toml with the results:
   ```
   julia --project=env -e 'using Pkg; Pkg.add(["Gaugefields", "JACC", "QCDMeasurements", "LatticeDiracOperators", "StableRNGs", "JLD2", "Wilsonloop"])'
   ```
   Then check the versions against `juliaqcd/references/feature-map.md`
   (`julia --project=env -e 'using Pkg; Pkg.status()'`).
3. Run the checks on a small lattice with the same group and dimension:
   ```
   julia --project=env $SKILLS/juliaqcd-generate/scripts/check_hmc.jl colors=3 lattice=4,4,4,4
   ```
   For other cases give the group and a small lattice of the same
   dimension, for example `colors=2 lattice=4,4,4` or `colors=2
   lattice=8,8`. Every line must say PASS. See "What the checks test"
   below; for an improved action, `check_hmc_improved.jl` (see "Improved
   gauge actions"). It writes a few small JLD2 files to `workdir=` (default: a new
   temporary directory). About 2 minutes and 1.5 GB for 4⁴ SU(3): start it
   without asking (entry skill, "Which machine"). When the user asks
   whether the HMC works, the checks are the first half of the answer;
   the second is a short chain with `hmc_puregauge.jl` (at a β the user
   gives) and `monitor.jl`, reporting the thermalization cut and any WARN.
   Start the checks at once and plan the chain.
4. Measure the cost with `hmc_puregauge.jl` at the production β: about 10
   trajectories on the production lattice give the seconds per trajectory
   (recorded in `history.csv`) and the memory directly; extrapolate from a
   smaller lattice only when even that is too long (the time hardly
   depends on β, the acceptance does). If the user asks only how long a
   run takes and gives no β, the timing trial may use any β; say so, and
   keep β blank in the settings table rather than marking a value as
   default. Before the trial, give the estimate from
   `juliaqcd/references/cost.md`: the measured seconds per trajectory
   times the ratio of volumes, of steps, and the number of trajectories,
   in one line, marked as an estimate from the machine it was measured
   on. The trial replaces it. Tuning `steps` takes about 100
   trajectories after thermalization; count them in the budget. The cost per trajectory grows roughly in
   proportion to the volume and to the number of steps; memory grows with
   the volume (one SU(N) link field in d dimensions is d × V × N² × 16
   bytes, and the run keeps about ten such fields; for SU(3) in 4D one
   field is about 38 MB on 16⁴ and 0.6 GB on 32⁴). Show the user hours,
   memory, disk (one checkpoint is one link field, written every
   `save_every` trajectories, default 50), and the number of
   configurations, and get approval before the production run. For a
   production ensemble, propose the cold and hot pair of step 6 and let the
   user decide; the estimate then covers both.
5. Production run, on a workstation or cluster node:
   ```
   julia --project=env $SKILLS/juliaqcd-generate/scripts/hmc_puregauge.jl \
       out=runs/NAME colors=3 lattice=16,16,16,32 beta=BETA ntraj=NTRAJ \
       steps=STEPS seed=1234
   ```
   BETA and NTRAJ come from the user. Run it detached with a log (for
   example `nohup ... > runs/NAME.log 2>&1 &`) on a machine that will not
   sleep; if it stops, `restart=true` continues it. The script refuses to write into an
   existing directory. To continue a run, repeat the same arguments with
   `restart=true` and a larger `ntraj`; the restarted chain is identical to
   an uninterrupted one (checked on 300 trajectories). Take the arguments
   from the run's `meta.toml`, and restart with the same package versions
   (its `[packages]` and the kept `Manifest.toml`), on the machine where it
   ran unless the user says otherwise. Before relaunching, find out why it
   stopped from its log; do not assume a cause.

   Choosing `steps`: rms ΔH grows like √V δτ², so when the volume grows by
   a factor f, multiply the number of steps by about f^(1/4) to keep the
   acceptance. Measured with τ = 1 and 20 steps: acceptance 0.96 on 4⁴
   SU(3) at β = 5.67, and 0.98 on 4³ SU(4) at β = 10.08, more than needed
   on such small lattices. For 16³×32 (f = 512) the rule gives about
   20 × 512^(1/4) ≈ 95 steps as a starting point. Aim for 0.7 to 0.9 and
   adjust after a short run.

   Far from equilibrium the force is large, so a hot start can need more
   steps than the equilibrium run. Measured on 6⁴ SU(3) at β = 5.7: a hot
   start with 20 steps accepted none of 400 trajectories (ΔH ≈ 7.5) and
   never left its start; a cold start with 30 steps had acceptance 0.94.
   The monitor reports a stuck chain as FAIL ("chain moves"). The default
   start is cold for this reason; a hot start needs more steps while it
   thermalizes.

   `q_every` (default 10 in 4D) flows a copy of the configuration to
   measure Q. It costs time; set `q_every=0` when Q is not wanted, for
   example in a β scan at small N_t.
6. Check the run before measuring anything:
   ```
   julia $SKILLS/juliaqcd-generate/scripts/monitor.jl runs/NAME
   ```
   Report every WARN to the user with its suggested action. A FAIL means the
   ensemble is wrong; do not measure on it.

   The halves test in the monitor can pass while a slow mode is still
   drifting (for example near a phase transition, or at large N). For a
   production ensemble, also run one chain from a cold start and one from a
   hot start with different seeds, and check that the plaquette (and Q in
   4D) agree after the cut.

## What a run writes

`runs/NAME/` holds `meta.toml` (parameters with the action, and c0 and c1
for an improved action; versions; host), a copy of the
`Manifest.toml`, `checkpoints/conf_NNNNNN.jld2`, `state.toml` for restart,
and `history.csv` with one line per trajectory:

| Column | Meaning |
|---|---|
| `traj`, `dH`, `exp_minus_dH`, `accepted` | HMC bookkeeping |
| `plaquette` | `measure_plaquette`, normalized: 1 on a cold field, average over all d(d−1)/2 planes |
| `polyakov_re`, `polyakov_im` | `measure_polyakov_loop`: the loop along the last direction, trace divided by N |
| `Q` | clover Q after a flow of `flow_time`, every `q_every` trajectories (4D); NaN otherwise |
| `seconds` | wall time of the trajectory |
| `rectangle` | improved actions only (last column): ⟨Re tr R / N⟩ over sites, planes, and both orientations; 1 on a cold field |

The Polyakov loop is recorded but no check here tests it. For a
deconfinement study take |P| (its average over Z(N) sectors is zero on a
finite lattice), one run per β with `q_every=0`, check each run with the
monitor, and treat the susceptibility and the peak position as glue code
(entry skill, "Requests outside what is tested here").

## Improved gauge actions (Iwasaki, Symanzik, DBW2)

`hmc_puregauge.jl action=NAME` runs pure-gauge HMC with

S = β Σ_x [c0 Σ_{μ<ν} (1 − Re tr P / N) + c1 Σ_R (1 − Re tr R / N)],
c0 = 1 − 8 c1,

where R runs over both orientations (2 × 1 and 1 × 2) of the rectangle in
every plane, so that β = 2N/g² at tree level as for the Wilson action.

| `action=` | c1 | Source (in `scripts/common.jl`) |
|---|---|---|
| `wilson` (default) | 0 | |
| `iwasaki` | −0.331 | Iwasaki, arXiv:1111.7054, model IM11 |
| `symanzik` | −1/12 | tree-level Lüscher–Weisz, Commun. Math. Phys. 97 (1985) 59 |
| `dbw2` | −1.4088 | QCD-TARO, hep-lat/9911033 (some papers use −1.4069) |
| `rectangle` with `c1=<value>` | given | the user's paper |

The β of an improved action is not comparable with a Wilson β (the same
lattice spacing needs a much smaller β; see the default β of the check
below for the size of the difference): take β, and any
plaquette or scale to compare with, from a paper with the same action
and the same c1 (entry skill, "Values from the literature"). Check that
the paper's normalization is the one above; another normalization of β
or c0 gives a different ensemble without any error. `c1=` is accepted
only with `action=rectangle`, every extent must be at least 3, and the
run's `meta.toml` records the action, c0, c1, and the normalization.
`history.csv` gets a last column, `rectangle`. A restart stops if
`action=` or `c1=` differs from `meta.toml`. Without `action=` the run is
Wilson, with the same output as before.

Before a production run, check on 4⁴ with the same action and group:

```
julia --project=env $SKILLS/juliaqcd-generate/scripts/check_hmc_improved.jl action=iwasaki colors=3 lattice=4,4,4,4
```

| Check | What a failure means |
|---|---|
| Action value = plain-array implementation (`LatticeReference.jl`), hot and thermalized fields | wrong loops (a missing orientation), coefficients, or normalization |
| c1 = 0 gives the Wilson trajectory exactly (same seed) | the plaquette term or β/2 rule differs from the Wilson action |
| Reversibility; rms ΔH ∝ δτ²; links in SU(N); ⟨exp(−ΔH)⟩ = 1; β = 0: ⟨P⟩ = ⟨R⟩ = 0 | as in `check_hmc.jl` |
| ⟨P⟩ and ⟨R⟩ of HMC = an independent single-link Metropolis on plain arrays, same action and β, within 4σ | the chain does not sample this action (a wrong c1, a missing orientation, a momentum normalization changed alone) |
| ⟨P⟩ and ⟨R⟩ of the Gaugefields heat bath with the same action = the Metropolis | the general-action heat bath (not used by the scripts) samples another distribution |

The default β is intermediate (⟨P⟩ ≈ 0.6 on 4⁴ SU(3): Iwasaki 2.2,
Symanzik 4.0, DBW2 0.75; scaled with N²/9 for SU(N)); the errors of ⟨P⟩
are about 0.001, so the comparison resolves a shift of 0.004. The Wilson
strong- and weak-coupling values of `check_hmc.jl` do not apply here.
`selftest_hmc_improved.jl` breaks the action in four ways (one
orientation only, c0 = 1 instead of 1 − 8 c1, the sign of c1, c1 halved
with c0 consistent) and the momentum width in one, and confirms that each
fails the known-value comparison (and the action value, where the action
is wrong). On 4⁴ SU(3) Iwasaki the broken chains were 66σ to 556σ away
(one orientation only: ⟨P⟩ 0.670 against 0.599); halving c1 moved ⟨P⟩
by 0.25, so a shift of 0.004 corresponds to an error in c1 of roughly
0.003, if the dependence is linear. A c1 that differs only in the
fourth digit (DBW2 −1.4088 or −1.4069) is beyond its resolution.

Cost: the check takes 2.5 to 3 minutes and 1.7 GB on one core for 4⁴
SU(3), compilation included; the self-test takes about 12 minutes. One trajectory of an improved action
costs about 4 times a Wilson trajectory with the same steps: on 8⁴
SU(3) with 10 steps, 0.63 s against 0.15 s, with 1.5 GB peak memory for
either (one core of an Apple M4, Gaugefields 1.1.13). On 4⁴ SU(3)
20 steps gave acceptance 0.93 to 0.95 at the default β of all three
actions; scale `steps` with the volume as for Wilson and tune after a
short run.

The check passed for Iwasaki, Symanzik, and DBW2 on 4⁴ SU(3), Iwasaki on
4³ SU(2), and c1 = −0.2 on 3⁴ SU(3). On 3⁴ Gaugefields finds no
automatic site coloring for the heat bath with rectangles (an
ArgumentError); the check then uses `coloring=:sequential`, as the error
message advises.

Not tested: improved actions in two dimensions and SU(N) beyond 3 (the
code is the same; run the check there first), with dynamical
fermions (`hmc_wilson.jl` has the Wilson gauge action only), on GPUs or
with MPI (rectangles need a halo of width 2 there), and the continuum
values (scale, T_c) of these actions.

## Dynamical Wilson and clover fermions (Nf = 2)

`hmc_wilson.jl` runs HMC with two degenerate flavors of Wilson
(`csw=0`) or Wilson–clover fermions and the Wilson plaquette gauge action,
for SU(N) in four dimensions, with fermion boundary conditions periodic in
space and antiperiodic in time. With `rho > 0` the fermions see
`smear_iterations` steps of isotropic stout smearing (all links; the gauge
action stays on the thin links) and the force is pulled back to the thin
links. It writes the same files as `hmc_puregauge.jl`, so `monitor.jl` and
the measurements read the run.

1. Settings table: as for pure gauge, plus κ, c_SW (0 for plain Wilson),
   and the smearing (ρ and the number of steps, or none). All come from
   the user or a paper; κ_c and c_SW are not taken from memory (entry
   skill, "Values from the literature"). Say that the action is the Wilson
   plaquette action with Nf = 2, the integrator Sexton–Weingarten with the
   fermion force on the outer `steps` and the gauge force `n_fast` (default
   4) times inside each, and the solver tolerance `eps_cg` (default 1e-14,
   on the squared relative residual).
2. Run `check_fermion.jl` in `juliaqcd-measure` (the operator against the
   reference), then the checks with the production κ, c_SW, and smearing:

   ```
   julia --project=env $SKILLS/juliaqcd-generate/scripts/check_hmc_wilson.jl \
       colors=3 lattice=4,4,4,4 kappa=0.13 csw=1.5 rho=0.1 smear_iterations=2
   ```

   | Check | What a failure means |
   |---|---|
   | S_F after the heat bath = \|ξ\|², and \|ξ\|²/(4NV) = 1 | pseudofermion drawn with the wrong operator (D instead of D†) or the wrong noise width |
   | S_F = φ†(D†D)⁻¹φ of `FermionReference` | action, operator, or solver differs from the reference on the same (smeared) links |
   | stout links = reference, ρ → 0 leaves them | smearing parameters or staples differ |
   | κ = 0: fermion force = 0 | force not built from the operator |
   | reversibility to the solver tolerance | non-symmetric integrator or state carried between steps |
   | rms ΔH ∝ δτ² | fermion force (or its stout pullback) not the gradient of S_F |
   | ⟨exp(−ΔH)⟩ = 1, links in SU(N) | energy not conserved in a way Metropolis cannot fix |

   `selftest_hmc_wilson.jl` shows that a force with the wrong κ, a stout
   pullback with the wrong ρ, and φ = Dξ are each caught.
3. Measure the cost with a short trial, as for pure gauge; the time per
   trajectory grows with κ (solver iterations) and with the volume.
   Measured on one core of an Apple M4 (2026-11-11): 4⁴ SU(3), κ = 0.12,
   10 steps: 0.35 s (Wilson) and 0.57 s (clover, two stout steps); 4³×8,
   κ = 0.13, stout, 12 steps: 2.3 s per trajectory.
4. Production:

   ```
   julia --project=env $SKILLS/juliaqcd-generate/scripts/hmc_wilson.jl out=runs/NAME \
       colors=3 lattice=8,8,8,16 beta=BETA kappa=KAPPA csw=CSW ntraj=N steps=STEPS seed=1234
   ```

   Monitor with `monitor.jl` as for pure gauge. Acceptance falls as κ
   approaches κ_c; raise `steps` and keep `tau = 1`.

A restart (`restart=true`) continues the chain with the same momenta,
pseudofermions, and Metropolis numbers, but not bit for bit: the solver
starts from a different initial guess after a restart, so ΔH differs at
the level of the solver tolerance (seen: 4e-7, with the same accept
decisions and plaquettes equal to 1e-15).

Not covered: odd Nf of Wilson type (RHMC; see the feature map for its
history), domain-wall fermions, even-odd preconditioning, Hasenbusch
mass preconditioning, multiple time scales beyond the two levels here,
GPU and MPI. These go through LatticeQCD.jl or `juliaqcd-extend`.
Staggered fermions: next section.

## Dynamical staggered fermions (Nf = 4, or Nf = 2 and 1 by RHMC)

`hmc_staggered.jl` runs HMC with one-link (unimproved Kogut–Susskind)
staggered fermions and the Wilson plaquette gauge action, for SU(N) in
four dimensions with even extents, fermion boundary conditions periodic in
space and antiperiodic in time. It needs LatticeDiracOperators 1.1.8 or
later (earlier versions had wrong stored Nf = 1 rational tables; see the
feature map). It writes the same files as `hmc_wilson.jl` (`meta.toml`
records `fermion = "staggered"`, `mass`, `nf`), so `monitor.jl` reads the
run.

| Item | LatticeDiracOperators 1.1.8 (`FermiAction(D, Dict("Nf" => nf))`, `"Dirac_operator" => "staggered"`) |
|---|---|
| operator | D = m + ½ Σ_μ η_μ(x) [U_μ(x) χ(x+μ̂) − U_μ(x−μ̂)† χ(x−μ̂)]: the factor ½ is in the hops and the bare mass m is added as is. Some codes write 2m + Σ η (…), twice this D with the same m; compare conventions before comparing masses |
| phases | η_μ(x) = (−1)^{x₁+…+x_{μ−1}}, coordinates counted from 0 |
| nf = 4 | one staggered field (four tastes), no rooting: φ = P_e D†ξ on the even sites, S_F = φ†(D†D)⁻¹φ, weight det D |
| nf = 2, 1 | RHMC, rooted: φ = r₊(D†D) ξ on all sites, S_F = \|r₋(D†D) φ\|², weight det(D†D)^{nf/8}; r₊ ≈ x^{nf/16} and r₋ ≈ x^{−nf/16} with 15 poles, the force from r_MD ≈ x^{−nf/8} with 10 poles; LatticeDiracOperators' stored tables for x in [0.0004, 64] |
| mass range | the spectrum of D†D lies in [m², m² + 16], so the tables need m ≥ 0.02; the script stops below that for nf = 2, 1 |

1. Settings table: as for pure gauge, plus the mass m and nf (4, 2, or 1)
   from the user, and the statement that nf = 2 and 1 use the rooted
   determinant (see the caveats below). The integrator is
   Sexton–Weingarten as for Wilson (`steps`, `n_fast`), the solver
   tolerance `eps_cg` (default 1e-14, squared relative residual).
2. Run `check_staggered.jl` in `juliaqcd-measure` (the operator against
   the reference), then the HMC checks with the production mass and nf:

   ```
   julia --project=env $SKILLS/juliaqcd-generate/scripts/check_hmc_staggered.jl colors=3 lattice=4,4,4,4 mass=0.1 nf=4
   julia --project=env $SKILLS/juliaqcd-generate/scripts/check_hmc_staggered.jl colors=3 lattice=4,4,4,4 mass=0.1 nf=2
   ```

   The reference is `FermionReference.jl`: the dense D on the same links,
   M = D†D, and its eigen-decomposition for the exact powers M^p.

   | Check | What a failure means |
   |---|---|
   | \|ξ\|²/(NV) = 1; heat bath φ = P_e D†ξ (nf = 4; zero on odd sites) or M^{nf/16}ξ (RHMC) of the reference | wrong noise width, operator, projection, or rational function in the heat bath |
   | nf = 4: ⟨S_F⟩ over 20 heat baths = NV/2; RHMC: S_F right after the heat bath = \|ξ\|² | the pseudofermion distribution is not exp(−S_F) |
   | S_F = φ† M^{−p} φ of the reference, p = 1 or nf/8 | action, power, or solver |
   | RHMC: the spectrum of M lies in [0.0004, 64], r₊ and r₋ accurate to 1e-8, r_MD to 1e-4 on it | mass too small for the stored tables, or a wrong table |
   | −P·F = dS_F/dε along U → exp(εP)U (central differences with Richardson extrapolation, solver at 1e-22) | the force is not the gradient of S_F |
   | nf = 4: \|F\| ∝ m⁻² for m = 16, 32, 64 | a force term that does not come from the solve |
   | reversibility to the solver tolerance | non-symmetric integrator or state carried between steps |
   | rms ΔH ∝ δτ², from the first step count with rms ΔH < 0.5 | as above, seen in the integrator |
   | ⟨exp(−ΔH)⟩ = 1 on a short chain at that step count, links in SU(N) | energy not conserved in a way Metropolis cannot fix |

   Measured on 4⁴ SU(3), m = 0.1 (one core of an Apple M4,
   LatticeDiracOperators 1.1.8): nf = 4, about 2.3 minutes and 1.8 GB;
   nf = 2, about 2.5 minutes and 1.8 GB, compilation included. The rational approximations were
   accurate to 1.5e-9 (r₊, r₋) and 2.2e-6 (r_MD) on the spectrum
   [0.010, 5.3]; the RHMC force matched the difference of the action to
   7e-6, the size of the r_MD error, the nf = 4 force to 1e-8.
   `selftest_hmc_staggered.jl` shows that a force with the mass ·1.05, a
   force from the other nf (2 ↔ 1), and φ = D†ξ on all sites (the weight
   of nf = 8) are each caught; about 16 minutes.
3. Cost and steps. The nf = 4 force is stiff at small mass: on 4⁴ SU(3)
   with m = 0.1, rms ΔH was 5e5 with 4 steps, 9e2 with 8, 0.5 with 16, and
   0.1 with 32, while nf = 2 gave 0.7 with 4 steps. For nf = 4 at small
   mass start from many steps (at m = 0.1 on 4⁴, at least 16; smaller
   masses need more, not measured here) and tune with a short run; the
   check finds the step count where rms ΔH < 0.5 and prints it. Measured with τ = 1:
   nf = 4, 32 steps, 0.85 s per trajectory (acceptance 0.98); nf = 2,
   10 steps, 1.1 s (acceptance 0.97), both 4⁴ SU(3), m = 0.1.
4. Production:

   ```
   julia --project=env $SKILLS/juliaqcd-generate/scripts/hmc_staggered.jl out=runs/NAME \
       colors=3 lattice=8,8,8,8 beta=BETA mass=MASS nf=NF ntraj=N steps=STEPS seed=1234
   ```

   Monitor with `monitor.jl`. Restarts behave as for `hmc_wilson.jl`.

Caveats to tell the user:

- Rooting (nf = 2, 1) takes a root of the four-taste determinant; at
  finite lattice spacing this is not a local theory, and its validity is
  debated. Say that the run uses it.
- The one-link operator has large taste breaking at coarse lattice
  spacings; physics runs use improved operators (HISQ, asqtad), which are
  not tested here. LatticeDiracOperators has HISQ (`"Dirac_operator" =>
  "HISQ"`, halo 3) and NHYP-smeared staggered actions; for those see
  `juliaqcd-extend`.
- The mass m is the bare mass of the normalization above, with no
  renormalization; κ-like comparisons with Wilson runs are meaningless.

Measurements on these runs: `juliaqcd-measure`, "Staggered fermions"
(the operator, the eight local meson correlators, the condensate, and the
eigenvalues on a configuration). `measure_mesons.jl` is for Wilson-type
valence quarks; on a staggered run it looks for a κ in `meta.toml` that
is not there.

Not tested: HISQ and smeared staggered fermions, even-odd preconditioning
with RHMC, several pseudofermions (multiple roots), Hasenbusch, 2 + 1
flavors (separate light and strange terms), improved gauge actions with
staggered fermions, GPU and MPI.

## Low acceptance

Check, in this order:

1. Is the acceptance counted after thermalization? A hot start accepts
   little until it thermalizes.
2. Is `steps` scaled with the volume (the f^(1/4) rule above)? This is the
   usual cause.
3. In the user's own HMC code: the action coefficient (β/2 with plaquettes
   and their adjoints), the momentum width and `momentum_denominator`
   changed together, a symmetric integrator (QPQ), Metropolis with
   exp(−ΔH). See "Conventions that cause silent errors".
4. ⟨exp(−ΔH)⟩ = 1 and rms ΔH ∝ δτ²: if either fails, there is a bug, and
   more steps only hide it.

`check_hmc.jl` tests the HMC of this skill, not other code. To check a
script the user wrote, or one you wrote during the task, run it at the β
values of the checks (β = 0, strong coupling, weak coupling), compare its
plaquette with `check_hmc.jl`'s numbers, and apply the tests of
`juliaqcd-extend`, "Checking the user's code or your own"; or move to
`hmc_puregauge.jl`. `monitor.jl` reads the
`history.csv` columns above; a log from another script can be converted
to that header (glue code), leaving `Q` as NaN if it is absent.

## Conventions that cause silent errors

- Wilson action. `push!(action, β/2, plaquettes)` with the plaquettes and
  their adjoints, and the MD potential −Re(evaluate_GaugeAction)/N, give
  S = β Σ (1 − Re tr P / N). Using β instead of β/2 doubles the coupling;
  the strong- and weak-coupling checks catch this.
- Momentum normalization. The Gaugefields default is width 1 with kinetic
  term p²/2. The Grid and Bridge++ convention is width √2 with
  `momentum_denominator=2`. Change both together or neither. Changing only
  the width to √2 is, after rescaling the MD time by √2, HMC at β/2: the
  acceptance and ⟨exp(−ΔH)⟩ look healthy, and only the strong- and
  weak-coupling checks reveal it (the plaquette moves to its β/2 value).
  The trajectory lengths differ by √2 between the two conventions.
- Random streams. `hmc_puregauge.jl` uses the hot-start seed `seed`, the
  momentum seed `seed + 1` with `sweep = trajectory`, and a Metropolis
  uniform that depends only on (seed, trajectory). Record the seed with the
  results.
- Groups. JuliaQCD v1 provides SU(N) and, in two dimensions, U(1). For SO(N),
  Sp(2N), G₂, or any other group, go to `juliaqcd-extend`.

## What the checks test

`check_hmc.jl` runs on the lattice you give it:

| Check | What a failure means |
|---|---|
| Reversibility: +τ then −τ returns U and H | integrator not symmetric, or state leaks between steps |
| rms ΔH ∝ δτ² (slope 2 ± 0.2) | force is not the gradient of the action, or integrator order is wrong |
| Every link in SU(N) after the run | exponential map or reunitarization broken |
| ⟨exp(−ΔH)⟩ = 1 | energy not conserved in a way the Metropolis step cannot fix (for example a non-symmetric integrator) |
| β = 0: ⟨P⟩ = 0 | measurement normalization |
| Strong coupling: ⟨P⟩ = u(β), the one-link integral computed by Haar Monte Carlo | coupling or action normalization, inconsistent momentum normalization |
| Weak coupling: 1 − ⟨P⟩ = (N² − 1)/(dβ) within 10 % | the same, and dimension handling |

A green acceptance rate and ⟨exp(−ΔH)⟩ = 1 do not show that the chain
samples the intended β; only the known values do.

`selftest_hmc.jl` runs `check_hmc.jl` on three deliberately broken setups
(β doubled, a first-order non-symmetric integrator, momentum width changed
alone) and confirms each is caught; run it after changing the checks.
`selftest_monitor.jl` does the same for `monitor.jl` on synthetic histories.

For 4⁴ SU(3), `check_hmc.jl` takes about 2 minutes on one core and about
1.5 GB of memory, most of it compilation.

## What the monitor reports

| Item | PASS when | If not |
|---|---|---|
| chain moves | some trajectory accepted in the second half | the chain is stuck at its start: more steps, or `start=cold` |
| thermalization | after the cut, the two halves agree within 3σ | run longer |
| acceptance | between 0.6 and 0.95 | change `steps` |
| ⟨exp(−ΔH)⟩ = 1 | within 3σ (FAIL beyond 5σ) | find the bug before anything else |
| ⟨ΔH⟩ = ⟨ΔH²⟩/2 | within 3σ | step size too large for the relation, or a bug |
| plaquette | at least 50 independent samples | run longer |
| topological charge (4D) | Q changes and at least 20 independent measurements | frozen: results that depend on topology are unreliable; tell the user before measuring |

Errors and autocorrelation times use the Γ method with automatic windowing
(Wolff, hep-lat/0306017), implemented in `scripts/stats.jl`.
