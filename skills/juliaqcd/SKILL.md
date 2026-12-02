---
name: juliaqcd
description: "Entry point for lattice gauge theory with JuliaQCD v1 and later (Gaugefields.jl, LatticeDiracOperators.jl, QCDMeasurements.jl, LatticeMatrices.jl, Wilsonloop.jl, LatticeQCD.jl). Use to generate configurations, measure observables, analyze lattice data, set the scale, reproduce a paper or an ILDG ensemble, implement a paper's method, add a gauge group, action, operator, dimension, or fermion representation, translate pre-v1 code (an UndefVarError for an old name), find where something is in the JuliaQCD source, debug (an error, a NaN, a failing check, a hung run, a disagreement with a reference), or speed up a run or the user's code without changing its results. Tested: pure-gauge HMC and measurements, quenched Wilson and clover mesons, Nf = 2 Wilson and clover HMC (optionally on stout links), group checks. Routes to the matching juliaqcd-* skill and enforces the common workflow: settings table, small-lattice checks, approval before production."
---

# JuliaQCD

Status: v0.0.1. Written and tested: pure-gauge HMC (Wilson, Iwasaki, Symanzik, DBW2), Nf = 2 Wilson and Wilson–clover HMC (optionally on stout links), staggered HMC (Nf = 4, and Nf = 2 and 1 by RHMC), and their monitoring (`juliaqcd-generate`), pure-gauge measurements with the gradient flow, t0, w0, Wilson loops, and the potential, Wilson and Wilson–clover meson correlators with effective masses, quenched and at the unitary point of Nf = 2 ensembles, the staggered operator, its meson correlators and chiral condensate, and the eigenvalues of the Wilson, Wilson–clover, and staggered operators (`juliaqcd-measure`), the gauge-group reference implementation, and checks for an overlap operator built by the user on JuliaQCD parts (JuliaQCD v1 has none) (`juliaqcd-extend`). The other sub-skills give procedures without tested scripts of their own (`juliaqcd-setup`, `juliaqcd-analyze`, `juliaqcd-visualize`, `juliaqcd-reproduce`).

## Working with the user

Researchers who run lattice jobs give short requests and expect the work done, not a list of questions. These rules decide what a reply looks like; the workflow below decides what gets checked.

- Answer first. The first one or two sentences answer the question or give the result (a number with its error, PASS or FAIL, where a run stands). Then the settings table or the plan, short; longer explanations only when asked. In a diagnosis the first sentence says what you check first and what you need from the user, not a cause: a cause comes from their data and the smallest reproduction (`references/debugging.md`).
- Act before asking. Work that needs no physics parameter and no approval starts at once, while the questions wait: the environment, the small-lattice checks, reading the user's files and run folders, `monitor.jl`, an analysis of existing data. Say in one line what you start, on which machine, and what it costs.
- Ask only what the user must decide: physics parameters, the paper, the production machine, approvals. Look up everything else first (files, `meta.toml`, logs, `Manifest.toml`, the installed source, the paper named). At most three questions in one reply, at the end, each with your recommendation first. Missing physics parameters are one question: the blank rows of the settings table. Something with one right answer is not a question: write what you will do and why in one line, and do it.
- "What do you think", "consider", "would it work" ask for an answer: give it and start nothing. "Run", "go ahead", "start" ask for action.
- Answer "how long" and "how much memory" at once, from `references/cost.md`: measured seconds per trajectory and one line of arithmetic, marked as an estimate from the machine it was measured on. A short trial on the user's machine then replaces it; report both and the ratio.
- Keep `juliaqcd-notes.md` in the project folder and read it first in every conversation. It holds only what the user decided, with the date: settings, standing approvals ("checks on this laptop without asking", "production on the workstation"), options the user rejected (do not propose them again), runs (name, machine, status, expected end), and the next step. Do not write rules into it that the user did not give.
- Report on runs at milestones only (started, a check passed or failed, a FAIL or WARN from the monitor, finished): where it stands, the next step, and what waits on the user; an expected end time for running work; results in one line with errors. When a run finishes, say so without being asked. Judge success from outputs a program can check (exit status, PASS lines, rows in `history.csv`), not from a look at a screen.
- Say what is untested once, in one line at the end of the reply, naming it.
- End with the next step as one or two choices, your recommendation first.

## Common workflow

Every request that runs a simulation or a measurement follows these four steps, in this order. A question that needs no lattice (for example a property of a group) skips them and goes straight to the matching check. A diagnosis (low acceptance, an error message) starts by reading the user's files and output; it needs a settings table only when it leads to a new run.

1. Show a settings table. For generation: group, dimension, lattice size, action and couplings, boundary conditions, algorithm, number of configurations (and whether it includes thermalization), seed. For measurements: input ensemble (path, format, number of configurations), operator and its parameters (mass or κ, c_SW, fermion boundary conditions, smearing), and exactly what to compute (which observable, which eigenvalues and how many, flow times, source positions). Each entry carries its source (the user's message, a paper with page and equation number, or a default). Physics parameters (group, dimension, lattice size, action, couplings, masses, c_SW, boundary conditions, input ensemble) must come from the user or a paper: leave them blank and ask, never fill them in by guessing. "QCD" means SU(3) in four dimensions. Algorithmic parameters (number of MD steps, trajectory length, seed, start, length of a trial run) may take a default, marked "default" in the table. A question the user dismisses or leaves unanswered is not an answer and not an approval: keep the physics parameters blank, write nothing that needed the user's agreement, run only what needs neither, and end with the list of what you need.
2. Run a small lattice first. The checks choose their own couplings, so they can run before the user has given the production values.
3. Pass the verification checks for the case at hand: `check_hmc.jl` in `juliaqcd-generate` for HMC, `check_measure.jl` in `juliaqcd-measure` for measurements and the flow, `check_fermion.jl` in `juliaqcd-measure` for Wilson-type operators and meson correlators, `check_group.jl` in `juliaqcd-extend` for a gauge-group implementation. When no check covers the request, say so in the table and in the result. Every check script also takes `json=<path>`, which writes each check with the numbers behind it (value, error, reference, tolerance) to a JSON file, also when the script stops with an error; use it to keep or compare check results.
4. Show the cost estimate (hours, memory, disk, number of configurations) and get the user's approval before any production run or job submission. Give the estimate from `references/cost.md` at once, then measure it with a short trial on the production machine; do not quote a time from general knowledge.

Do not overwrite existing configurations.

## Where files go

Work in the user's project folder, never inside the plugin. Write `SKILLS` for the plugin's `skills` folder: the parent of this skill's base directory, which contains `juliaqcd-generate/`, `juliaqcd-measure/`, and the others. The commands in the skills use these paths:

- `env/`: the Julia environment, created once in the project folder (`juliaqcd-generate`, step 2). Keep its `Manifest.toml` with the results.
- `runs/NAME/`: one generated ensemble, written by `hmc_puregauge.jl`; measurements go to `runs/NAME/measure/`.
- `$SKILLS/<skill>/scripts/<script>.jl`: the scripts, called in place. For example `julia --project=env $SKILLS/juliaqcd-generate/scripts/check_hmc.jl colors=3 lattice=4,4,4,4`.

The scripts of one skill load files from another (for example `check_hmc.jl` loads `juliaqcd-extend/scripts/GaugeGroups.jl` by relative path). To run on another machine, copy the whole `skills` folder there, directly (not through a laptop for large data), and set `SKILLS` to the copy. Every script stops on an argument it does not know; read its header for the accepted ones.

## Which machine

Creating the environment downloads the packages and precompiles them (several minutes, network access). Anything that loads JuliaQCD compiles first: about 1.5 to 2 GB of memory and a minute before the first result. The checks take 30 seconds to a few minutes on one core.

- Scripts that use only the standard library (`monitor.jl`, `analyze_ensemble.jl`, `analyze_mesons.jl`, `selftest_analysis.jl`, `check_group.jl`) are light and may run anywhere.
- Checks and short trials (a few minutes, up to about 2 GB, one at a time): run them without asking, on the machine the user works on, and say so in one line. Ask first only when the project notes say so or the machine is short of memory.
- Always ask before: production runs and job submissions; anything longer than about half an hour or larger than a few GB, on any machine; work on a shared machine that holds large resources for long; deleting or overwriting files; anything sent outside (a push, an issue, a message).
- Production runs and full-ensemble measurements: on a workstation or cluster node. If the user has only a laptop, show the estimate and let them decide.
- The scripts run as one process on the CPU (`process_grid` = 1). GPU and MPI have no tested procedure here (`juliaqcd-setup`).

## Routing

| Request | Skill | Status here |
|---|---|---|
| Install, versions, results that changed after an update, a `MethodError` or `UndefVarError` from inside a package, GPU, MPI | `juliaqcd-setup` | procedure only; tested CPU environment in `juliaqcd-generate` |
| Generate configurations (Wilson action, pure gauge or Nf = 2 Wilson or clover fermions, optionally on stout links), monitor thermalization, acceptance, autocorrelation, topology freezing, low acceptance | `juliaqcd-generate` | tested |
| Plaquette, Wilson loops, potential, gradient flow scales, topological charge, meson correlators | `juliaqcd-measure` | tested |
| Polyakov loop | `juliaqcd-generate` (recorded in `history.csv`) | recorded, no check |
| Dirac eigenvalues (Wilson, Wilson–clover) | `juliaqcd-measure` | tested route on one configuration; no ensemble script; staggered not tested |
| Jackknife, effective masses, fits, extrapolations, error budget | `juliaqcd-analyze` | jackknife and m_eff tested; fits not yet |
| Figures, histograms, pictures of a configuration | `juliaqcd-visualize` | procedure only; histograms with BlockJackknife.jl |
| Reproduce an arXiv paper, or measure on configurations from elsewhere (ILDG, NERSC, a colleague) | `juliaqcd-reproduce` | procedure only |
| Build a new group, action (other than the plaquette-plus-rectangle actions, which `juliaqcd-generate` runs and tests), smearing, operator, flow; change dimension or group | `juliaqcd-extend` (a question only about where to change the code: the row "Where something is in the JuliaQCD source") | groups tested |
| Implement a method from a paper (a new operator, propagator, action, or algorithm) | `juliaqcd-reproduce` to read the paper, then `juliaqcd-extend` and "Requests outside what is tested here" below | procedure only; tests are written with the new parts |
| Where something is in the JuliaQCD source, or what to change to add a feature | this skill, "Questions about the code" (`references/code-map.md`) | map of the registered versions; locations and reasons, no code unless asked |
| Debug: an error, a NaN, a failing check, a run that hangs, values that disagree with another code or an earlier run | this skill, `references/debugging.md` (it points to the specific tables in the other skills) | procedure only: settings and inputs first, smallest reproduction, stage by stage |
| Speed up a run, a measurement, or the user's code; profile; find the best number of threads, ranks, or GPUs | this skill, `references/performance.md` | procedure only: reference outputs first, every change classified and compared |
| Properties of a gauge group (kind of representation, generators, invariant tensors) | `juliaqcd-extend` (`check_group.jl`, `references/groups.md`) | tested |
| First steps for a beginner | this skill: run `check_hmc.jl` on 4⁴ (no β needed), then a short chain, `monitor.jl`, and `check_measure.jl`. The chain needs a β and a lattice from the user; a beginner without one can take them from their supervisor or a textbook example they name | tested |

## Scope

Only JuliaQCD v1 and later, on the standard path built on LatticeMatrices.jl and JACC. If the user pastes code written for v0.6 or earlier, translate it with `references/legacy-api.md` instead of running it as is. If the old name comes from inside a package (for example `run_wizard()` failing with a `MethodError`), the environment mixes old and new versions: see `juliaqcd-setup`.

Before claiming that a feature exists, check it against `references/feature-map.md` (versions, what each package provides, and what is not available) and, when in doubt, against the installed package source (`pathof(Gaugefields)` gives its folder).

## Requests outside what is tested here

When a request is not covered by a tested script (a method from a paper, a new propagator or operator, dynamical fermions other than Nf = 2 Wilson or clover, eigenvalues, other actions, other file formats, fits, histograms):

1. Tell the user that no tested procedure exists here for it, and what is tested nearby.
2. Split the request into the parts it needs and show a table: each part, whether JuliaQCD or a standard Julia package already provides it (name the function, from `references/feature-map.md` or the package source), and what is missing. For example, a propagator of a new operator needs the operator, a solver, sources, and contractions; JuliaQCD has the solvers (CG, BiCGStab, multishift CG), so only the operator and whatever else is missing are written. For a method from a paper, take the parts from the paper's equations, with equation numbers (`juliaqcd-reproduce`).
3. Use every existing part as it is: `hmc_wilson.jl` for Nf = 2 Wilson or clover HMC and LatticeQCD.jl for other dynamical fermions, `dirac_matrix` of `juliaqcd-measure` with Arpack for Wilson and clover eigenvalues (`EigenvalueMeasurement` stops on the current field type, feature map), `GaugeAction` with `Wilsonloop` loops for other gauge actions, the JuliaQCD solvers, field types, and integrators. Do not write your own version of a part JuliaQCD already has. The plain-array implementations in this plugin (`FermionReference.jl`, `LatticeReference.jl`, `GaugeGroups.jl`) are test oracles: use them in the tests of a new part, never as the base of the part itself, which is built on the JuliaQCD types and operators. If an existing part has a known problem (feature map), use the workaround given there, or tell the user and ask. A reader for a configuration file format JuliaQCD lacks (openQCD, MILC; NERSC before Gaugefields 1.1.12) is not a part to write here; it belongs in Gaugefields (`juliaqcd-reproduce`).
4. Write the missing parts after the user agrees to the table, in the user's project folder (a separate package that depends on JuliaQCD), never inside the plugin. Make them compatible with JuliaQCD: its field and gauge-field types, new operators and actions as new types with multiple dispatch, the same calling conventions (`mul!`, `gauge_configuration`, the constructors of the package being extended), JACC for loops over sites, and no change to its public APIs. `juliaqcd-extend` gives the details (`juliaqcd-extend/references/development.md`).
5. Every new part gets tests in the package's `test/` folder that do not trust the new code: an independent implementation with plain arrays or a dense matrix on a small lattice, the symmetries it must have (gauge covariance, γ₅-hermiticity), forces against finite differences, reversibility and ΔH ∝ δτ² for anything in molecular dynamics, known limits (free field, cold configuration, strong coupling), and a deliberately broken version that the tests must catch. Run them on a small lattice before any production use.
6. Smaller glue code (loops over configurations, collecting outputs, counting a histogram, a ratio such as χ_t = ⟨Q²⟩/V, a fit with an existing package) follows the same rule. Take errors from the tested helpers `jackknife` and `choose_bin` in `juliaqcd-measure/scripts/analysis.jl`.
7. Present the results as unverified by this skill set and name the tests that passed. Report a missing or broken JuliaQCD feature to the user, who can pass it to the JuliaQCD developers (issue tracker of the package).

## Questions about the code

When the user asks where something is in the JuliaQCD source, or what to change to build something ("where is the halo exchange done?", "what do I touch to add a new Dirac operator?", "where are the RHMC coefficients?"):

1. Read `references/code-map.md` (versions, how the packages fit, where to look first), then the file of each package the question involves in `references/code-map/`. For the registered versions it names, the map gives the files of each package, the main types and functions with their lines, and where to make changes for a new operator, action, observable, gauge group, or dimension.
2. Line numbers move between versions. Find the user's installed version (`Pkg.status()` in their environment, or their `Manifest.toml`). If it differs from the map's, or the map has no line, locate the definition in the installed source (`pathof(Gaugefields)` gives `src/Gaugefields.jl`; search its folder for the name) before citing it, and say which version the line is from. If no installation can be checked (no environment, no `Manifest.toml`, no shell), cite the map's version, say that the line has not been checked against the user's version, and ask for `Pkg.status()`.
3. Answer with the package and version, the file and line, and the reason: what the type or function does, what calls it, and what a change there must keep compatible (the calling conventions, other packages that dispatch on the type). For "what do I touch", list the places in the order they would be changed.
4. Answer with locations and reasons only. Do not write the implementation unless the user asks for it; the user may be writing it themselves. When they do ask, follow "Requests outside what is tested here".
5. When the map does not cover the question, search the installed source, and say that the answer comes from the source, not from the map.

A question about where to change something stays here even when building the feature belongs to `juliaqcd-extend` (a new group, operator, or action): answer it from the map, and add only the questions that decide which places apply (for a new group, which theory is meant; `juliaqcd-extend`). Move to `juliaqcd-extend` and its workflow when the user asks to build it.

## Values from the literature

Do not take a lattice spacing, a scale (√t0, r0, w0 in fm), a critical κ, a c_SW, a critical coupling (the β of a transition), or a plaquette value from memory, not even for a rough statement. Ask the user, or read the paper they name and quote it with page, table, or equation number. When the paper and the user's request disagree (for example a β the paper does not have), show both and let the user choose. If the user has no paper, propose one from `references/literature.md` (definitions of r0, t0, w0; r0/a and t0/a² for the Wilson gauge action; FLAG for physical values; non-perturbative c_SW), then read it.
