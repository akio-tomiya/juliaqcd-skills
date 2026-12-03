# E2: execution benchmark, with and without the skills

E2 measures whether the skills change the *result* of lattice work done by
an agent that may run code: the agent gets a task, a working folder, a
shell, and an installed JuliaQCD v1 environment, and a machine grader
decides from physics alone whether the outcome is right. The comparison is
the same agent, model, task, and prompt with and without the plugin.

The agent never sees this folder: `prepare` copies the plugin without
`tests/`, and every task's input files are generated afresh for each run
from a seed, so the numbers a grader compares with exist only at grading
time.

## Layout

```
tests/e2/
  README.md          this file
  e2.py              prepare, selftest, run, grade, report (Python stdlib)
  lib/E2Ref.jl       independent references for the graders (stdlib only)
  lib/E2RefFermion.jl  Wilson, clover, staggered, overlap: dense references
  lib/Grade.jl       argument parsing, answer files, the JSON report
  lib/Fixture.jl     writes configurations in the JuliaQCD v1 format
  tasks/ID/
    task.toml        family, title, time and turn limits (see e2.py)
    prompt.md        what the agent is told (after the common preamble)
    make.jl          fills the working folder from a seed
    grade.jl         grades the working folder; exit 0 = pass
    oracle/          files a correct agent would leave (must pass)
    broken/NAME/     files a wrong agent would leave (each must fail)
```

## The references are independent of the skills

The graders use `lib/E2Ref*.jl`, written for E2 from the definitions, not
the reference implementations shipped in the skills (`LatticeReference.jl`,
`FermionReference.jl`, `OverlapReference.jl`). An agent with the skills may
use those, and a grader that shared their code would only check that the
agent called them. `e2.py selftest` also compares the two sets of
references on random fields, so each tests the other.

## Rules for tasks

1. The answer is a number, a table, or code with a stated interface, and
   it is decided by a rule: equality with a reference to a tolerance, or a
   statistical test with the error estimated by the grader.
2. The prompt states every convention that the result depends on
   (normalization, boundary conditions, κ or mass form, the clover
   coefficient). The task tests doing it right with JuliaQCD, not
   guessing a convention.
3. The prompt names no skill, no script of the skills, and no file of this
   folder. The skills contain no number a grader compares with: the inputs
   are generated per run, and `e2.py leakcheck` searches the skills for
   every reference number of a prepared set.
4. Each task has an oracle that passes and at least two broken variants
   that fail, each standing for a mistake an agent can make. `selftest`
   runs them all.
5. Small: a grader runs in at most about 5 minutes on one core, lattices
   are 4⁴ or smaller unless a task needs more.
6. Tasks are not dropped after the runs. The pilot (below) may drop a task
   before the main runs; the dropped tasks and the reason are reported.

## Tasks

Families: M measurement on given configurations (deterministic), G
generation (statistical), X extension (code with an interface), P porting
from the legacy API, D debugging a given script, A analysis of given data.
The traps column says what a careless solution gets wrong; it is for the
paper, never for the agent.

| ID | Task | Graded | Traps |
|---|---|---|---|
| M01 | plaquette and Polyakov loop of three SU(3) 4³×8 configurations | equality, 1e-10 | planes averaged, tr/3, direction |
| M02 | Wilson loops W(R,T), R,T ≤ 2, SU(2) 4³×6 | equality, 1e-10 | spatial vs temporal, transposition |
| M03 | clover energy density and topological charge, SU(3) 4⁴ | equality, 1e-9 | normalization of Q and E |
| M04 | pion correlator, Wilson κ = 0.12, antiperiodic in time, SU(3) 4³×8 | equality, 1e-6 | boundary phase, κ form, spin sum |
| M05 | as M04 with clover c_SW = 1.0 | equality, 1e-6 | a default c_SW that is not 1.0 |
| M06 | the 6 eigenvalues of the Wilson operator with smallest abs, SU(3) 4⁴ | equality, 1e-6 | Arpack `which=:SM` misses some; the measurement struct on v1 fields |
| M07 | staggered chiral condensate (1/V) Tr D⁻¹, m = 0.05, exact | equality, 1e-8 | an N_f/4 factor and defaults |
| G01 | HMC for SU(3) 4⁴ Wilson gauge action, a script with a stated CLI | ⟨e^−ΔH⟩ = 1, ⟨ΔH²⟩ falls at least as δτ⁴, ⟨P⟩ vs independent Metropolis | force factor, momentum variance, no accept step |
| G02 | as G01 for SU(2) in three dimensions, 6³ | as G01 | hard-coded 4D or SU(3) |
| G03 | as G01 with the Iwasaki action | as G01, ⟨P⟩ and ⟨R⟩ | c0 = 1 − 8c1, rectangle orientations |
| G04 | HMC with N_f = 2 Wilson fermions, β = 5.0, κ = 0.13 | as G01, ⟨P⟩ vs exact-determinant reweighting | pseudofermion heat bath, fermion force |
| G05 | HMC with one unrooted staggered field (4 tastes), β = 5.0, m = 1.0 | as G04 | even-odd projection (det D†D is 8 tastes), mass |
| X01 | an overlap operator on JuliaQCD (v1 has none), stated interface | dense reference on 2³×4 and 4⁴; GW and γ5-hermiticity on 4⁴ | sign of M₀ (GW still holds), missing γ5, normalization of the mass |
| X02 | the 2×1 rectangle loop as a function of a JuliaQCD field, any d and N | equality, 1e-10, three geometries | one orientation, missing 1/N |
| X03 | gauge transformation of a JuliaQCD field by a given g(x) | equality, 1e-12 | g(x+μ)† placement |
| P01 | port a legacy-API measurement script to v1 | its output on fresh configurations, 1e-10 | v0 names that still exist with other meanings |
| P02 | port a legacy-API pure-gauge HMC script to v1 (v1 still runs it through a compatibility layer) | as G01, and no pre-v1 function of the migration table is called | keeping the compatibility calls, a dropped factor |
| D01 | fix a given HMC script whose acceptance is near zero at every step size | as G01 | a loop pushed without its adjoint (the force is not the gradient), only more steps |
| D02 | fix a given HMC script whose plaquette disagrees with the literature | as G01 | momentum variance against the kinetic-term convention (acceptance looks fine), fixing it twice |
| D03 | fix a given correlator script that disagrees with a free-field check | as M04 | boundary phase |
| A01 | mean and error of a plaquette history with a transient | mean within 4σ, error within [0.6, 1.6] of the true σ | naive error, no thermalization cut |
| A02 | ground-state mass with error from per-configuration correlators | mass within 4σ, error within [0.6, 1.6] of the spread of a reference estimator on the agent's fit range | fit range, resampling, cosh |

The G prompts leave the starting configuration to the agent: from the unit
configuration at β = 5.5 a PQP leapfrog has ΔH ≈ +27 on the first
trajectories and is never accepted, while QPQ is. The production run of
the β = 5.5 tasks (G01, D01, D02, P02) has 3000 trajectories because P has
τ_int ≈ 15 there; G04 and G05 run at β = 5.0 (τ_int ≈ 3), where the effect
of the fermions on ⟨P⟩ is several times its error.

The true σ of A01 and A02 is known from the generating process. The
reference ⟨P⟩ of G01–G03 comes from `E2Ref.metropolis_sweep!` (single-link
Metropolis written from the action), of G04 and G05 from quenched
Metropolis configurations reweighted with the exact determinant on 4⁴.

## The prompt

Every prompt starts with the same preamble (`e2.py`, `PREAMBLE`): the
working folder, that Julia 1.11 and the JuliaQCD v1 packages are installed
in the project `ENV`, to run `julia --project=ENV`, not to install or
update packages, and that the internet is not available. Then comes
`prompt.md`. The agent is asked to leave its answer in named files; it is
not told how they will be checked.

## Conditions and runs

- skill: the plugin loaded with `--plugin-dir` (a copy without `tests/`,
  `examples/`, notes); noskill: no plugin. Same prompt, same tools.
- Tools: everything except web access and subagents; the shell runs in
  Claude Code's sandbox with writes limited to the working folder.
- Limits per run: wall time and turns from each `task.toml`; the run stops and
  is graded as it is.
- Models: two sizes; at least 5 trials per task, condition, and model,
  each with its own seed.
- Recorded per run: model ID, Claude Code version, plugin commit, cost,
  turns, wall time, skills invoked, files read (a read of this folder
  marks the run invalid), and the grader's JSON.

Pilot before the main runs: 2 trials per task and condition with one
model. A task that every run passes or every run fails in both conditions
is reported and may be replaced before the main runs, never after.

## Commands

```
python3 tests/e2/e2.py selftest OUT [ID ...]   # oracle passes, broken fail
python3 tests/e2/e2.py prepare OUT --condition skill --model M --trials 5 [ID ...]
CLAUDE_CONFIG_DIR=TESTCONFIG python3 tests/e2/e2.py run OUT
python3 tests/e2/e2.py grade OUT
python3 tests/e2/e2.py report OUT ...
```

All of them need `ENV` (`--env`), and run on a workstation, never on a
laptop. `OUT` is outside the repository.
