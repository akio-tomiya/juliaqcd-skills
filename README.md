# juliaqcd-skills

[日本語](README.ja.md)

Agent skills for lattice gauge theory with [JuliaQCD](https://github.com/akio-tomiya/LatticeQCD.jl) (v1 and later), for Claude Code and Codex.

Status: early version. Written and tested: pure-gauge HMC with the Wilson, Iwasaki, Symanzik, and DBW2 actions, Nf = 2 Wilson and Wilson–clover HMC (optionally on stout-smeared links), and staggered HMC (Nf = 4, and Nf = 2 and 1 by RHMC), with run-quality monitoring (`juliaqcd-generate`); pure-gauge measurements with the gradient flow, t0, w0, Wilson loops, and the static potential, Wilson and Wilson–clover meson correlators with effective masses on quenched and Nf = 2 configurations, staggered meson correlators and the chiral condensate, and the eigenvalues of the Wilson, Wilson–clover, and staggered operators (`juliaqcd-measure`); a reference implementation of gauge groups with checks, and checks for an overlap operator that the user builds on JuliaQCD parts, since JuliaQCD v1 has none (`juliaqcd-extend`). Every check script can also write its results as JSON (`json=<path>`). The other skills give procedures without tested scripts of their own. The tests of the skills themselves are described in [tests/README.md](tests/README.md).

## What it is for

Install the skills, then ask in plain language, for example:

- "Run quenched SU(3) HMC at β = 6.0 on a 16^4 lattice, 1000 trajectories, on our workstation, and show me the plaquette history."
- "Show me a histogram of the topological charge, with error bars."
- "I want the propagator of the overlap operator of arXiv:hep-lat/9707022. Implement it first."
- "Change the gauge group of this code from U(1) to SU(N)."
- "Where is the Wilson–Dirac operator defined in JuliaQCD, and which files would I touch to add a new fermion action?"

Questions about the code are answered with the package, version, file, and line, and the reason to look there, from a map of the registered versions (LatticeMatrices 1.2.11, Gaugefields 1.1.13, LatticeDiracOperators 1.1.6, QCDMeasurements 1.0.2, Wilsonloop 0.1.5). The skill checks the installed versions first, and writes no code unless asked.

The skills put verification first. Every request goes through a settings table, a small-lattice trial, and checks that print pass or fail, before any production run. For pure-gauge HMC the checks are reversibility, ΔH scaling with the step size squared, links staying in SU(N), and known values at β = 0, strong coupling, and weak coupling. A good acceptance rate and ⟨exp(−ΔH)⟩ = 1 do not show that the chain samples the intended β; the known values do. For measurements, every number is compared with an independent implementation on plain arrays, and in two dimensions generation and measurement together reproduce the exact area law W(R,T) = u(β)^(RT). Each check is itself tested against deliberately broken code (`selftest*.jl`).

More prompts, with what the agent should do, are in [examples/prompts.md](examples/prompts.md).

## Skills

| Skill | Role |
|---|---|
| `juliaqcd` | Entry point; routes the request and sets the common workflow |
| `juliaqcd-setup` | Environment, versions, GPU, MPI |
| `juliaqcd-generate` | Configuration generation and run-quality monitoring |
| `juliaqcd-measure` | Measurements |
| `juliaqcd-analyze` | Statistical analysis and error budget |
| `juliaqcd-visualize` | Figures and visualization |
| `juliaqcd-reproduce` | Reproduction from ILDG ensembles and arXiv papers |
| `juliaqcd-extend` | New groups, actions, operators, flows |

## Install

Claude Code:

```
/plugin marketplace add akio-tomiya/juliaqcd-skills
/plugin install juliaqcd-skills@juliaqcd-skills
```

Codex: copy the folders under `skills/` into your Codex skills directory. (Not tested yet.)

Then create a JuliaQCD environment once:

```
julia --project=env -e 'using Pkg; Pkg.add(["Gaugefields", "JACC", "QCDMeasurements", "LatticeDiracOperators", "StableRNGs", "JLD2", "Wilsonloop"])'
```

Compiling JuliaQCD takes about 1.5 GB of memory. Run the checks and the simulations on a workstation or cluster node rather than a laptop with little memory; the skills do the same.

## Supported versions

Julia 1.11 and 1.12, JuliaQCD v1 and later (Gaugefields 1.1.10 and later, and so on; see `skills/juliaqcd/references/feature-map.md`). Code written for v0.6 or earlier is translated with `skills/juliaqcd/references/legacy-api.md`, not run as is.

## Reporting problems

Open an issue at https://github.com/akio-tomiya/juliaqcd-skills/issues, in English or Japanese. Please include the request you gave the agent, the Julia and package versions (the `Manifest.toml` of the environment), and the output of the check that failed. A bug in a JuliaQCD package itself belongs to that package's repository; if you are not sure which it is, report it here.

## Citation

If you use JuliaQCD, cite arXiv:2409.03030.

## License

MIT
