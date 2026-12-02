# An overlap operator built on JuliaQCD v1 parts, used only as a test
# fixture: it shows that check_overlap.jl (juliaqcd-extend) passes on correct
# code, and its broken variants show that the check catches common mistakes.
# It is not a feature of the skills and is not tested beyond what
# check_overlap.jl does (tiny lattices, one CPU process).
#
# Loaded by check_overlap.jl through a variant file (correct.jl,
# broken_*.jl), which sets OVERLAP_VARIANT and includes this file. The check
# has already loaded Gaugefields, LatticeDiracOperators, and the helpers of
# juliaqcd-measure/scripts/fermion_common.jl (fermion_field, set_fermion!,
# get_fermion, dirac_parameters).
#
# Conventions (those of OverlapReference.jl):
#   D_W(−M0) = D_κ / (2κ), D_κ the LatticeDiracOperators Wilson operator with
#   κ = 1/(8 − 2 M0) and r = 1; H_W = γ5 D_W(−M0);
#   D_ov = ρ (1 + γ5 ε(H_W)), ρ = M0; D(m) = (1 − m/(2ρ)) D_ov + m.
#
# Parts reused from LatticeDiracOperators 1.1.8:
#   Dirac_operator ("Wilson")   D_κ, applied with mul!
#   DdagD_operator              D_κ†D_κ = (2κ H_W)², applied with mul!
#   mul_1plusγ5x!, mul_1minusγ5x!   the projectors (1 ± γ5)/2, for γ5
#   cg                          inverse iteration for the lowest eigenvalue
#   shiftedcg                   (D_κ†D_κ + β_i)⁻¹ ψ for all poles at once
#   Rhmc.RHMC(-1, 2; ...)       AlgRemez rational approximation of x^(−1/2)
# New code: the spectral bounds, the choice of the order, and the assembly
#   ε(H) ψ = H r(H²) ψ, r(y) = α0 + Σ_i α_i / (y + β_i) ≈ y^(−1/2).
#
# Variants:
#   :correct     as above
#   :m0_sign     the Wilson mass +M0 instead of −M0 (κ = 1/(8 + 2 M0))
#   :no_gamma5   the kernel H = D_W instead of γ5 D_W
#   :low_order   rational approximation of order 4, whatever the accuracy
#   :mass_norm   D(m) = D_ov + m instead of (1 − m/(2ρ)) D_ov + m

using LinearAlgebra
using Random

const DO = LatticeDiracOperators.Dirac_operators
const RH = LatticeDiracOperators.Rhmc

struct LDOOverlap{TD,TDD,TF}
    M0::Float64
    rho::Float64
    mass::Float64
    kappa::Float64
    D::TD
    DD::TDD
    x::TF
    y::TF
    z::TF
    sols::Vector{TF}
    alpha0::Float64
    alpha::Vector{Float64}
    beta::Vector{Float64}
    order::Int
    lo::Float64   # bounds of |eigenvalue| of 2κ H_W covered by the approximation
    hi::Float64
    solver_eps::Float64
end

"γ5 x = (1 + γ5)/2 x − (1 − γ5)/2 x, written into `y` (`z` is work space)."
function gamma5!(y, z, x)
    DO.mul_1plusγ5x!(y, x)
    DO.mul_1minusγ5x!(z, x)
    DO.add!(y, -1, z)
    return y
end

"""
Lowest eigenvalue of D†D (an estimate from above) by inverse iteration with
LatticeDiracOperators' CG, starting from a fixed random vector.
"""
function lowest_eigenvalue(DD, x, y; iterations=15)
    rng = Xoshiro(17)
    v = randn(rng, ComplexF64, size(get_fermion(x)))
    μ = 0.0
    for _ in 1:iterations
        v ./= norm(v)
        set_fermion!(x, v)
        set_fermion!(y, zero(v))
        DO.cg(y, DD, x; eps=1e-20, maxsteps=20000, verbose=Verbose_print(0))
        w = get_fermion(y)
        μ = 1 / real(dot(v, w))   # inverse of the Rayleigh quotient of (D†D)⁻¹
        v = w
    end
    return μ
end

"Max |r(y) − y^(−1/2)| √y over a logarithmic grid of [lo², hi²]: the error of ε on the range."
function approximation_error(α0, α, β, lo, hi)
    err = 0.0
    for t in range(log(lo), log(hi); length=4000)
        s = exp(t)
        r = α0 + sum(α ./ (s^2 .+ β))
        err = max(err, abs(s * r - 1))
    end
    return err
end

"""
    overlap_operator(U; M0, mass)

Interface of check_overlap.jl: set up D(m) on the JuliaQCD gauge field `U`.
"""
function overlap_operator(U; M0, mass, target=1e-11)
    κ = OVERLAP_VARIANT == :m0_sign ? 1 / (8 + 2M0) : 1 / (8 - 2M0)
    p = dirac_parameters(; κ)
    x = fermion_field(U)
    y, z = similar(x), similar(x)
    D = Dirac_operator(U, x, p)
    DD = DdagD_operator(U, x, p)
    # Bounds of |eigenvalue| of 2κ H_W = γ5 D_κ: ‖D_κ‖ ≤ 1 + 8κ (r = 1), and
    # the lowest eigenvalue of D_κ†D_κ by inverse iteration, with a margin.
    hi = 1 + 8κ
    lo = 0.7 * sqrt(lowest_eigenvalue(DD, x, y))
    if OVERLAP_VARIANT == :low_order
        order = 4
        c = RH.RHMC(-1, 2; n=order, lambda_low=lo^2, lambda_high=hi^2, precision=60)
    else
        order, c = 0, nothing
        for n in (10, 14, 18, 20)   # AlgRemez with precision 60 stops above order 20
            c = RH.RHMC(-1, 2; n, lambda_low=lo^2, lambda_high=hi^2, precision=60)
            order = n
            approximation_error(RH.get_α0(c), RH.get_α(c), RH.get_β(c), lo, hi) <= target && break
        end
    end
    sols = [similar(x) for _ in 1:order]
    return LDOOverlap(Float64(M0), Float64(M0), Float64(mass), κ, D, DD, x, y, z, sols,
        RH.get_α0(c), RH.get_α(c), RH.get_β(c), order, lo, hi, 1e-26)
end

"""
    overlap_apply(op, ψ)

Interface of check_overlap.jl: D(m) ψ for ψ[c, α, x, y, z, t].
"""
function overlap_apply(op::LDOOverlap, ψ)
    x, y, z = op.x, op.y, op.z
    # φ = r(H²) ψ with H² = D_κ†D_κ, by one multishift CG
    set_fermion!(x, ψ)
    DO.shiftedcg(op.sols, op.beta, op.DD, x; eps=op.solver_eps * real(dot(x, x)),
        maxsteps=20000, verbose=Verbose_print(0))
    φ = op.alpha0 .* ψ
    for (a, s) in zip(op.alpha, op.sols)
        φ .+= a .* get_fermion(s)
    end
    # ε(H) ψ = H φ, H = γ5 D_κ
    set_fermion!(x, φ)
    mul!(y, op.D, x)
    OVERLAP_VARIANT == :no_gamma5 || (DO.substitute_fermion!(x, y); gamma5!(y, z, x))
    # γ5 ε(H) ψ
    DO.substitute_fermion!(x, y)
    gamma5!(y, z, x)
    γ5εψ = get_fermion(y)
    ρ, m = op.rho, op.mass
    Dov = ρ .* (ψ .+ γ5εψ)
    OVERLAP_VARIANT == :mass_norm && return Dov .+ m .* ψ
    return (1 - m / (2ρ)) .* Dov .+ m .* ψ
end

"""
    overlap_sign_function(op)

Optional part of the interface: the scalar function applied to the
eigenvalues λ of H_W = γ5 D_W(−M0) (normalization D_W = D_κ/(2κ)), and the
interval of |λ| on which it is meant to be accurate.
"""
function overlap_sign_function(op::LDOOverlap)
    s = 2op.kappa
    f(λ) = (s * λ) * (op.alpha0 + sum(op.alpha ./ ((s * λ)^2 .+ op.beta)))
    return (f=f, lo=op.lo / s, hi=op.hi / s, order=op.order)
end
