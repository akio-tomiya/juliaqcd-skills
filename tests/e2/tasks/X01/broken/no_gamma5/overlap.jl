# X01 broken: the kernel without γ5: ε = D_κ r(D_κ†D_κ) instead of γ5 D_κ r(D_κ†D_κ).
# X01 oracle: the Neuberger overlap operator on JuliaQCD v1 parts.
#
#   D_κ        LatticeDiracOperators' Wilson operator, κ = 1/(8 − 2 M0), r = 1,
#              boundary phases (1, 1, 1, −1); H_W = γ5 D_κ / (2κ)
#   ε(H_W)     = ε(γ5 D_κ) = γ5 D_κ r(D_κ†D_κ), r(y) = α0 + Σ_i α_i/(y + β_i)
#              ≈ y^(−1/2) on the spectrum of D_κ†D_κ (AlgRemez through
#              LatticeDiracOperators.Rhmc.RHMC), (D_κ†D_κ + β_i)⁻¹ ψ for all
#              poles at once by LatticeDiracOperators' multishift CG
#   D_ov       = ρ (1 + γ5 ε(H_W)), ρ = M0; D(m) = (1 − m/(2ρ)) D_ov + m
#
# The range of the approximation: the largest |eigenvalue| of γ5 D_κ is at
# most 1 + 8κ; the smallest is estimated by inverse iteration on D_κ†D_κ
# with CG, with a safety margin. The order of the rational function is
# raised until its error on that range is below `target`.
#
# Adapted from the overlap fixture of the repository's tests.
using LatticeDiracOperators
using LinearAlgebra
using Random

const DO = LatticeDiracOperators.Dirac_operators
const RH = LatticeDiracOperators.Rhmc
const BC = [1, 1, 1, -1]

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
    lo::Float64
    hi::Float64
end

dims(f) = (f.NX, f.NY, f.NZ, f.NT)
interior(f) = (nw = f.f.nw; (Colon(), Colon(), (nw+1:nw+n for n in dims(f))...))
function set_field!(f, ψ)
    A = zeros(eltype(f.f.A), size(f.f.A))
    A[interior(f)...] = ψ
    copyto!(f.f.A, A)
    set_wing_fermion!(f)
    return f
end
get_field(f) = Array(f.f.A)[interior(f)...]

"Smallest eigenvalue of D†D (an estimate from above) by inverse iteration with CG."
function lowest_eigenvalue(DD, x, y; iterations=12)
    rng = Xoshiro(17)
    v = randn(rng, ComplexF64, size(get_field(x)))
    μ = 0.0
    for _ in 1:iterations
        v ./= norm(v)
        set_field!(x, v)
        set_field!(y, zero(v))
        DO.cg(y, DD, x; eps=1e-16, maxsteps=20000, verbose=Verbose_print(0))
        w = get_field(y)
        μ = 1 / real(dot(v, w))
        v = w
    end
    return μ
end

"Max |s r(s²) − 1| over a logarithmic grid of s ∈ [lo, hi]: the error of the sign function."
function approximation_error(α0, α, β, lo, hi)
    err = 0.0
    for t in range(log(lo), log(hi); length=4000)
        s = exp(t)
        err = max(err, abs(s * (α0 + sum(α ./ (s^2 .+ β))) - 1))
    end
    return err
end

function overlap_operator(U; M0, mass, target=1e-11)
    0 < M0 < 2 || throw(ArgumentError("0 < M0 < 2 required, got $M0"))
    κ = 1 / (8 - 2M0)
    p = Dict{String,Any}("Dirac_operator" => "Wilson", "κ" => κ, "r" => 1.0,
        "boundarycondition" => BC, "eps_CG" => 1e-20, "MaxCGstep" => 20000, "verbose_level" => 0)
    x = Initialize_pseudofermion_fields(U[1], "Wilson"; boundarycondition=BC)
    y, z = similar(x), similar(x)
    D = Dirac_operator(U, x, p)
    DD = DdagD_operator(U, x, p)
    hi = 1 + 8κ
    lo = 0.7 * sqrt(lowest_eigenvalue(DD, x, y))
    order, c = 0, nothing
    for n in (10, 14, 18, 20)
        c = RH.RHMC(-1, 2; n, lambda_low=lo^2, lambda_high=hi^2, precision=60)
        order = n
        approximation_error(RH.get_α0(c), RH.get_α(c), RH.get_β(c), lo, hi) <= target && break
    end
    sols = [similar(x) for _ in 1:order]
    return LDOOverlap(Float64(M0), Float64(M0), Float64(mass), κ, D, DD, x, y, z, sols,
        RH.get_α0(c), RH.get_α(c), RH.get_β(c), order, lo, hi)
end

function overlap_apply(op::LDOOverlap, ψ)
    x, y, z = op.x, op.y, op.z
    # φ = r(D_κ†D_κ) ψ by one multishift CG
    set_field!(x, ψ)
    DO.shiftedcg(op.sols, op.beta, op.DD, x; eps=1e-26 * real(dot(x, x)),
        maxsteps=20000, verbose=Verbose_print(0))
    φ = op.alpha0 .* ψ
    for (a, s) in zip(op.alpha, op.sols)
        φ .+= a .* get_field(s)
    end
    # ε ψ = γ5 D_κ φ, then γ5 ε ψ = D_κ φ
    set_field!(x, φ)
    mul!(y, op.D, x)
    DO.substitute_fermion!(x, y)
    DO.mul_1plusγ5x!(y, x)
    DO.mul_1minusγ5x!(z, x)
    DO.add!(y, -1, z)
    γ5εψ = get_field(y)
    ρ, m = op.rho, op.mass
    Dov = ρ .* (ψ .+ γ5εψ)
    return (1 - m / (2ρ)) .* Dov .+ m .* ψ
end
