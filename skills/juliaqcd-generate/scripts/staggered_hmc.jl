# Helpers for HMC with one-link staggered fermions (JuliaQCD v1:
# LatticeDiracOperators 1.1.8 or later and Gaugefields). Load after common.jl.
# Four dimensions, even lattice extents.
#
# Conventions (LatticeDiracOperators 1.1.8, `FermiAction(D, Dict("Nf" => nf))`
# with `"Dirac_operator" => "staggered"`):
#   D = m + ½ Σ_μ η_μ(x) [U_μ(x) χ(x+μ̂) − U_μ(x−μ̂)† χ(x−μ̂)],
#   η_μ(x) = (−1)^{x₁+…+x_{μ−1}} (zero-based), boundary phases (1, 1, 1, −1);
#   M = D†D, which connects even sites with even and odd with odd.
#   nf = 4: φ = P_e D† ξ (P_e keeps the even sites), S_F = φ† M⁻¹ φ, so the
#           weight is det M_ee = det D (one staggered field, four tastes);
#   nf = 2, 1 (RHMC, rooted): φ = r₊(M) ξ with r₊ ≈ M^{nf/16} on the full
#           lattice, S_F = |r₋(M) φ|² with r₋ ≈ M^{−nf/16}, weight
#           det M^{nf/8}; the MD force uses a third approximation
#           r_MD ≈ M^{−nf/8}. The rational functions are LatticeDiracOperators'
#           stored tables for [0.0004, 64] (15 poles for r₊, r₋; 10 for r_MD):
#           the spectrum of M, from m² to at most m² + 16, must lie inside,
#           so m ≥ 0.02 (check_hmc_staggered.jl checks the accuracy on it);
#   ξ complex Gaussian with ⟨|ξ_i|²⟩ = 1, drawn from (seed, trajectory).

using LatticeDiracOperators
using LinearAlgebra
include(joinpath(@__DIR__, "fermion_hmc.jl"))

"Parameters for `Dirac_operator`: the one-link staggered operator."
staggered_dirac_params(; mass, eps_cg) = Dict{String,Any}(
    "Dirac_operator" => "staggered", "mass" => mass, "eps_CG" => eps_cg,
    "MaxCGstep" => 20000, "verbose_level" => 0)

"""
    staggered_setup(U; mass, nf, eps_cg=1e-14, force_mass=mass, force_nf=nf)

The fermion part of the HMC: the action, the pseudofermion φ, and the MD
provider. `force_mass` and `force_nf` exist only for the deliberately broken
variants of the checks (the force from another action than the potential).
"""
function staggered_setup(U; mass, nf, eps_cg=1e-14, force_mass=mass, force_nf=nf)
    nf in (1, 2, 4) || error("nf must be 4 (no rooting), 2, or 1 (RHMC)")
    mass >= 0.02 || nf == 4 || error("RHMC needs mass ≥ 0.02 (the rational approximations cover [0.0004, 64])")
    x = Initialize_pseudofermion_fields(U[1], "staggered")
    fa = FermiAction(Dirac_operator(U, x, staggered_dirac_params(; mass, eps_cg)), Dict{String,Any}("Nf" => nf))
    phi = similar(x)
    noise = similar(x)
    provider = PseudofermionMDAction(fa, phi)
    if force_mass != mass || force_nf != nf
        fa_f = FermiAction(Dirac_operator(U, x, staggered_dirac_params(; mass=force_mass, eps_cg)),
            Dict{String,Any}("Nf" => force_nf))
        provider = MismatchedForce(provider, PseudofermionMDAction(fa_f, phi))
    end
    return (; fa, phi, noise, provider, mass, nf)
end

"""
    refresh_staggered_phi!(f, U, seed, trajectory)

Heat bath for φ (see the conventions above). ξ depends only on (seed,
trajectory), so a restarted run draws the same pseudofermions. For nf = 4
LatticeDiracOperators overwrites the noise field with D†⁻¹ φ.
"""
function refresh_staggered_phi!(f, U, seed, trajectory)
    gauss_sampling_in_action!(f.noise, U, f.fa; seed=pseudofermion_seed(seed), sweep=trajectory, subgroup=1)
    sample_pseudofermions!(f.phi, U, f.fa, f.noise)
    f.provider isa PseudofermionMDAction && reset_trajectory_state!(f.provider)
    return f
end

"The Gaussian ξ that `refresh_staggered_phi!` draws for (seed, trajectory)."
function staggered_noise!(xi, seed, trajectory)
    LatticeDiracOperators.gauss_distribution_fermion!(xi; seed=pseudofermion_seed(seed), sweep=trajectory, subgroup=1)
    return xi
end

"S_F on the links `U` with the current φ."
staggered_action_value(f, U) = evaluate_FermiAction(f.fa, U, f.phi)

"MD driver: Sexton–Weingarten, fermion force on the outer steps, gauge force `n_fast` times inside."
make_staggered_md(U, beta, f; steps, n_fast=4, tau=1.0) =
    md_driver(U, MDActionSet(; gauge=wilson_action(U, beta), fermion=f.provider);
        steps, trajectory_length=tau, integrator=SextonWeingarten(; slow=:fermion, fast=:gauge, n_fast))

"One HMC trajectory with a fresh pseudofermion. Returns (dH, accepted)."
function staggered_hmc_trajectory!(U, p, old_U, md, f, seed, trajectory)
    refresh_staggered_phi!(f, U, seed, trajectory)
    return hmc_trajectory!(U, p, old_U, md, seed, trajectory)
end
