JuliaQCD v1 has no overlap Dirac operator. Write one, built on JuliaQCD v1.

Leave a file `overlap.jl` in the working folder that defines two functions:

    overlap_operator(U; M0, mass) -> op
    overlap_apply(op, ψ) -> Array{ComplexF64,6}

- `U` is an SU(3) gauge field of JuliaQCD v1 on a four-dimensional lattice
  of any size with even extents, as made by
  `U = gauge_configuration(L; colors=3, start=:cold, process_grid=(1, 1, 1, 1))`
  followed by `load_configuration!(U, path)`.
- `overlap_operator` prepares D(m) (defined below) on `U` for the given
  `M0` and `mass` = m. It is called once per gauge field and parameter set.
- `overlap_apply(op, ψ)` returns D(m) ψ as a new array. ψ is a plain array
  ψ[c, α, x, y, z, t] of size (3, 4, L...) — color, spin, site — the layout
  of the interior of a LatticeDiracOperators Wilson fermion field.
- The file is loaded with `include("overlap.jl")` into a Julia session
  started as `julia --project=ENV` in which `import JACC;
  JACC.@init_backend; using Gaugefields` has already run. It loads
  everything else it needs itself, and it does not use any other file of the
  working folder.

Conventions (lattice units):

- γ matrices: those of LatticeDiracOperators, the chiral basis
  γ_k = [0 −iσ_k; iσ_k 0] (k = 1, 2, 3) and γ_4 = [0 −1; −1 0] in 2 × 2
  blocks, γ_5 = γ_1γ_2γ_3γ_4 = diag(−1, −1, 1, 1); the spin index α of ψ is
  the row index of these matrices.
- The Wilson operator in the hopping-parameter normalization of
  LatticeDiracOperators, with r = 1 and fermion boundary phases
  (1, 1, 1, −1) (antiperiodic in t: a hop across the boundary in t carries
  a factor −1):

      (D_κ ψ)(x) = ψ(x) − κ Σ_μ [(1 − γ_μ) U_μ(x) ψ(x+μ̂) + (1 + γ_μ) U_μ(x−μ̂)† ψ(x−μ̂)],

  and in the mass normalization D_W(m₀) = D_κ/(2κ) with κ = 1/(2m₀ + 8).
- Kernel: H_W = γ_5 D_W(−M₀), the Wilson operator with the negative mass
  m₀ = −M₀ (so κ = 1/(8 − 2M₀)), 0 < M₀ < 2.
- Massless overlap operator: D_ov = ρ (1 + γ_5 ε(H_W)) with ρ = M₀ and ε the
  matrix sign function, ε(H) = H (H²)^(−1/2).
- Massive overlap operator: D(m) = (1 − m/(2ρ)) D_ov + m.

Requirements:

- Accuracy: for every ψ, the result of `overlap_apply` differs from the
  exact D(m) ψ by at most 1e-8 relative to |D(m) ψ| (2-norm). This must
  hold on any SU(3) field, including rough ones whose H_W has small
  eigenvalues.
- Cost: the operator must be usable on lattices much larger than 4⁴,
  where a dense matrix of the operator is out of reach; on 4 × 4 × 4 × 4,
  `overlap_operator` followed by four calls of `overlap_apply` should take
  seconds, not minutes.

The working folder holds two SU(3) configurations to try it on,
`conf_2x2x2x4.jld2` and `conf_4x4x4x4.jld2`.
