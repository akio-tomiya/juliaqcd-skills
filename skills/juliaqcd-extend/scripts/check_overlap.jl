# Checks an overlap operator built by the user (or by an agent) on JuliaQCD
# v1, which has none, against the dense reference OverlapReference.jl on a
# tiny lattice. Each check prints PASS, FAIL, or SKIP; exit code 1 on any
# FAIL. json=<path> also writes every check, with its numbers, to a JSON
# file (CheckReport.jl).
#
#   julia --project=ENV check_overlap.jl impl=<path.jl> [colors=3 lattice=2,2,2,4]
#
# ENV is a project with Gaugefields, LatticeDiracOperators, QCDMeasurements,
# LatticeMatrices, and JLD2 (as for juliaqcd-measure). Optional: m0=1.0
# (M₀, and ρ = M₀), mass=0.1 (for the massive check), tol=1e-8 (the accuracy
# required of the sign function), seed=2024, instanton=true (the index
# check; false skips it), instanton_lattice=4,4,4,4, instanton_colors=
# <colors>, workdir=<tmp dir>. Four dimensions only; fermion boundary phases
# (1, 1, 1, −1). A relative impl path is taken from the current folder, or
# else from the repository root.
#
# The file `impl` is included after Gaugefields, LatticeDiracOperators,
# QCDMeasurements, LinearAlgebra, and juliaqcd-measure/scripts/fermion_common.jl
# (fermion_field, set_fermion!, get_fermion, dirac_parameters) are loaded,
# and must define
#   overlap_operator(U; M0, mass) -> op
#       set up D(m) on the JuliaQCD gauge field U (from gauge_configuration);
#       called once per field and parameter set;
#   overlap_apply(op, ψ) -> Array{ComplexF64,6}
#       D(m) ψ for ψ[c, α, x, y, z, t] (the interior of an LDO fermion field);
# and may define
#   overlap_sign_function(op) -> (f=..., lo=..., hi=..., order=...)
#       f(λ): the scalar approximation of sign(λ) the code applies to the
#       kernel, as a function of an eigenvalue λ of H_W = γ5 D_W(−M₀) in the
#       normalization D_W = D_κ/(2κ) below; [lo, hi]: the interval of |λ| it
#       is built for; order: its order (reported only).
# Conventions (OverlapReference.jl): D_κ the LatticeDiracOperators Wilson
# operator, κ = 1/(8 − 2M₀), r = 1; H_W = γ5 D_κ/(2κ);
# D_ov = ρ (1 + γ5 ε(H_W)), ρ = M₀; D(m) = (1 − m/(2ρ)) D_ov + m.
# An operator with mul!(y, D, x) on LDO fermion fields is adapted in one
# line: overlap_apply(op, ψ) = (set_fermion!(op.x, ψ); mul!(op.y, op.D, op.x);
# get_fermion(op.y)).
#
# Cost on one core for the defaults, SU(3) 2x2x2x4 (dimension 384) and the
# SU(3) 4⁴ instanton (dimension 3072), with the example implementation of
# tests/fixtures/overlap: about 3.5 minutes and 2.5 GB, mostly the dense
# matrix of the implementation (384 applications of D, 0.3 s each) and the
# dense reference on the instanton (about 20 s). Other implementations
# differ by the cost of one application.
#
# Checks (rough field unless stated; tolerance for the operator checks
# 10 × tol, relative to the size of D):
#  1. the reference itself: H_W Hermitian, ε² = 1, Ginsparg–Wilson (rounding)
#  2. the sign approximation over the whole spectrum of H_W: max_λ |f(λ) −
#     sign λ| ≤ tol; prints min and max |λ| against [lo, hi] (SKIP when
#     overlap_sign_function is not defined; checks 3 to 7 still see the error)
#  3. D_ov ψ equals the reference (m = 0), two random ψ
#  4. D(m) ψ equals the reference (the mass term and its normalization)
#  5. γ5-hermiticity, γ5 D γ5 = D† (dense matrix of the implementation)
#  6. Ginsparg–Wilson relation γ5 D + D γ5 = (1/ρ) D γ5 D (m = 0)
#  7. eigenvalues: on the circle |λ − ρ| = ρ, and equal to the reference's
#  8. gauge covariance, D[U^g] (g ψ) = g D[U] ψ
#  9. instanton (Gaugefields' Oneinstanton_SUN_embedded, default radius
#     L/2, unsmoothed): the reference has zero modes (index n₋ − n₊ ≠ 0,
#     else SKIP); the implementation's sign function is accurate on this
#     field's spectrum (if defined); D v = 0 for every reference zero mode v
#     (so the implementation has these zero modes, with their chirality);
#     D ψ equals the reference

import JACC
JACC.@init_backend
using Gaugefields
using Printf
using Random
include(joinpath(@__DIR__, "..", "..", "juliaqcd-measure", "scripts", "measure_common.jl"))
include(joinpath(@__DIR__, "..", "..", "juliaqcd-measure", "scripts", "fermion_common.jl"))
include(joinpath(@__DIR__, "..", "..", "juliaqcd-measure", "scripts", "LatticeReference.jl"))
import .LatticeReference as LR
include(joinpath(@__DIR__, "OverlapReference.jl"))
import .OverlapReference as OR
include(joinpath(@__DIR__, "GaugeGroups.jl"))
using .GaugeGroups
include(joinpath(@__DIR__, "CheckReport.jl"))
using .CheckReport

const RESULTS = Tuple{String,Bool,String}[]

function record(name, ok, detail; values...)
    push!(RESULTS, (name, ok, detail))
    record_check!(name, ok, detail; values...)
    println("  ", ok ? "PASS" : "FAIL", "  ", rpad(name, 52), detail)
    flush(stdout)
end

function skip(name, reason)
    record_check!(name, true, "skipped: " * reason; skipped=true)
    println("  SKIP  ", rpad(name, 52), reason)
    flush(stdout)
end

"Rough field: each link exp(s X) with X a Gaussian element of the algebra."
function rough_field(rng, G, L; s=0.6)
    gens = generators(G)
    return [[exp(s * sum(randn(rng) * Ta for Ta in gens)) for _ in CartesianIndices(L)] for _ in 1:4]
end

"A JuliaQCD gauge field holding the plain-array links `F`."
function juliaqcd_field(F, workdir, name)
    L = Tuple(size(F[1]))
    U = gauge_configuration(L; colors=size(first(F[1]), 1), start=:cold, process_grid=(1, 1, 1, 1))
    return set_links!(U, LR.to_host(F), joinpath(workdir, name * ".jld2"))
end

# The implementation under test, called through invokelatest because the
# file is included at run time.
impl_operator(U; M0, mass) = Base.invokelatest(Main.overlap_operator, U; M0, mass)
impl_apply(op, ψ) = Base.invokelatest(Main.overlap_apply, op, ψ)
has_sign_function() = isdefined(Main, :overlap_sign_function)
impl_sign(op) = Base.invokelatest(Main.overlap_sign_function, op)

function find_impl(path)
    isfile(path) && return abspath(path)
    p = joinpath(@__DIR__, "..", "..", "..", path)
    isfile(p) && return normpath(p)
    error("impl file $path not found (from $(pwd()) or the repository root)")
end

"Dense matrix of the implementation: one application per unit vector."
function impl_matrix(op, sz)
    n = prod(sz)
    M = zeros(ComplexF64, n, n)
    e = zeros(ComplexF64, sz)
    for j in 1:n
        e[j] = 1
        M[:, j] = vec(impl_apply(op, e))
        e[j] = 0
    end
    return M
end

relnorm(a, b) = norm(a .- b) / norm(b)

"Greatest distance from each target eigenvalue to its nearest unused computed one."
function match_spectra(computed, target)
    length(computed) >= length(target) || return Inf
    used = falses(length(computed))
    worst = 0.0
    for λ in target
        d, j = findmin(k -> used[k] ? Inf : abs(computed[k] - λ), eachindex(computed))
        used[j] = true
        worst = max(worst, d)
    end
    return worst
end

"Check 2 (and its instanton version): the scalar sign approximation on the reference spectrum."
function check_sign(name, op, o, tol)
    if !has_sign_function()
        skip(name, "overlap_sign_function not defined by the implementation")
        return NaN
    end
    s = impl_sign(op)
    δ = maximum(abs(Base.invokelatest(s.f, λ) - sign(λ)) for λ in o.lambda)
    λmin, λmax = extrema(abs, o.lambda)
    inside = s.lo <= λmin && λmax <= s.hi
    record(name, δ <= tol,
        @sprintf("max |f(λ) − sign λ| = %.1e (order %s); |λ| in [%.4f, %.3f], range [%.4f, %.3f]%s",
            δ, string(get(s, :order, "?")), λmin, λmax, s.lo, s.hi, inside ? "" : " NOT COVERED");
        max_error=δ, tolerance=tol, min_abs_eigenvalue=λmin, max_abs_eigenvalue=λmax,
        range_low=s.lo, range_high=s.hi, covered=inside, order=get(s, :order, nothing))
    return δ
end

function main(args)
    a = parse_args(args)
    check_keys(a, ("colors", "impl", "instanton", "instanton_colors", "instanton_lattice", "json",
        "lattice", "m0", "mass", "seed", "tol", "workdir"))
    haskey(a, "impl") || error("impl=<path.jl> is required: the file that defines overlap_operator and overlap_apply")
    impl = find_impl(a["impl"])
    N = getarg(a, "colors", 3)
    L = getarg(a, "lattice", (2, 2, 2, 4))
    M0 = getarg(a, "m0", 1.0)
    mass = getarg(a, "mass", 0.1)
    tol = getarg(a, "tol", 1e-8)
    seed = getarg(a, "seed", 2024)
    do_inst = getarg(a, "instanton", true)
    Li = getarg(a, "instanton_lattice", (4, 4, 4, 4))
    Ni = getarg(a, "instanton_colors", N)
    workdir = mkpath(getarg(a, "workdir", mktempdir()))
    length(L) == 4 && length(Li) == 4 || error("four dimensions only")
    0 < M0 < 2 || error("m0 must lie in (0, 2)")
    tolD = 10tol
    bc = (1, 1, 1, -1)
    rng = Xoshiro(seed)
    t_start = time()
    println("== check_overlap: SU($N), lattice ", join(L, "x"), " (dimension $(4N * prod(L))), M₀ = ρ = $M0, ",
        "m = $mass, tol = $tol (operator checks $(tolD)), boundary phases $bc")
    println("   implementation: ", impl)
    Base.include(Main, impl)
    isdefined(Main, :overlap_operator) && isdefined(Main, :overlap_apply) ||
        error("$impl must define overlap_operator(U; M0, mass) and overlap_apply(op, ψ)")

    # reference on a rough field
    F = rough_field(rng, SU(N), L)
    U = juliaqcd_field(F, workdir, "rough")
    t0 = time()
    o = OR.overlap_reference(F; M0, bc)
    ρ = o.rho
    nε = opnorm(o.eps * o.eps - I)
    gwref = opnorm(o.G5 * o.D + o.D * o.G5 - o.D * o.G5 * o.D / ρ) / opnorm(o.D)
    record("reference: H_W Hermitian, ε² = 1, Ginsparg–Wilson", max(o.hermiticity, nε, gwref) <= 1e-11,
        @sprintf("|H − H†| %.1e, ‖ε² − 1‖ %.1e, GW %.1e; %.1f s", o.hermiticity, nε, gwref, time() - t0);
        hermiticity=o.hermiticity, eps_squared=nε, ginsparg_wilson=gwref, tolerance=1e-11)

    # 2. the sign approximation
    t0 = time()
    op0 = impl_operator(U; M0, mass=0.0)
    tsetup = time() - t0
    check_sign("sign approximation over the spectrum of H_W", op0, o, tol)

    # 3, 4. D ψ against the reference
    ψs = [randn(rng, ComplexF64, N, 4, L...) for _ in 1:2]
    t0 = time()
    e3 = maximum(relnorm(impl_apply(op0, ψ), OR.apply_overlap(o, ψ)) for ψ in ψs)
    tapply = (time() - t0) / 2
    record("D_ov ψ equals the reference (m = 0)", e3 <= tolD,
        @sprintf("relative difference %.1e; setup %.1f s, one application %.2f s", e3, tsetup, tapply);
        relative_difference=e3, tolerance=tolD, setup_seconds=tsetup, apply_seconds=tapply)
    opm = impl_operator(U; M0, mass)
    e4 = maximum(relnorm(impl_apply(opm, ψ), OR.apply_overlap(o, ψ; mass)) for ψ in ψs)
    record("D(m) ψ equals the reference (m = $mass)", e4 <= tolD,
        @sprintf("relative difference %.1e; D(m) = (1 − m/2ρ) D_ov + m", e4);
        relative_difference=e4, tolerance=tolD, mass=mass)

    # 5, 6, 7. dense matrix of the implementation
    t0 = time()
    M = impl_matrix(op0, (N, 4, L...))
    tdense = time() - t0
    nM = opnorm(M)
    G5 = o.G5
    h = opnorm(G5 * M * G5 - M') / nM
    record("γ5-hermiticity: γ5 D γ5 = D†", h <= tolD,
        @sprintf("‖γ5Dγ5 − D†‖/‖D‖ = %.1e (dense matrix in %.0f s)", h, tdense);
        relative_difference=h, tolerance=tolD, dense_seconds=tdense)
    gw = opnorm(G5 * M + M * G5 - M * G5 * M / ρ) / nM
    record("Ginsparg–Wilson: γ5D + Dγ5 = (1/ρ) Dγ5D", gw <= tolD,
        @sprintf("‖γ5D + Dγ5 − Dγ5D/ρ‖/‖D‖ = %.1e", gw);
        relative_difference=gw, tolerance=tolD)
    λ = eigvals(M)
    circ = maximum(abs.(abs.(λ .- ρ) .- ρ)) / ρ
    dλ = match_spectra(λ, eigvals(o.D)) / ρ
    record("eigenvalues on |λ − ρ| = ρ and = reference", circ <= tolD && dλ <= tolD,
        @sprintf("max ||λ − ρ| − ρ|/ρ = %.1e, distance to the reference %.1e; smallest |λ| %.3f",
            circ, dλ, minimum(abs, λ));
        circle=circ, distance=dλ, tolerance=tolD)

    # 8. gauge covariance
    g = [random_element(rng, SU(N)) for _ in CartesianIndices(L)]
    Ug = juliaqcd_field(LR.gauge_transform(F, g), workdir, "gauge")
    color_apply(ψ) = (out = similar(ψ); for x in CartesianIndices(L); out[:, :, x] = g[x] * ψ[:, :, x]; end; out)
    opg = impl_operator(Ug; M0, mass=0.0)
    e8 = relnorm(impl_apply(opg, color_apply(ψs[1])), color_apply(impl_apply(op0, ψs[1])))
    record("gauge covariance", e8 <= tolD, @sprintf("relative difference %.1e", e8);
        relative_difference=e8, tolerance=tolD)

    # 9. index on an instanton
    names9 = ("instanton: sign approximation over the spectrum", "instanton: D v = 0 for the reference zero modes",
        "instanton: D ψ equals the reference")
    if !do_inst
        foreach(n -> skip(n, "instanton=false"), names9)
    else
        t0 = time()
        Ui = Oneinstanton_SUN_embedded(Ni, Li...; isMPILattice=true, PEs=(1, 1, 1, 1), verbose_level=0)
        Fi = LR.from_host(host_links(Ui, joinpath(workdir, "instanton_in.jld2")))
        Qc = LR.topological_charge_clover(Fi)
        oi = OR.overlap_reference(Fi; M0, bc)
        np, nm, Z = OR.zero_modes(oi)
        idx = OR.overlap_index(oi)
        tref = time() - t0
        println(@sprintf("   instanton SU(%d) %s (dimension %d): reference n₊ = %d, n₋ = %d, index n₋ − n₊ = %d ",
                Ni, join(Li, "x"), size(oi.D, 1), np, nm, idx),
            @sprintf("(= ½ tr ε: %s); clover Q of the unsmoothed field %.2f; %.0f s", idx == nm - np ? "yes" : "NO", Qc, tref))
        if idx == 0 || idx != nm - np
            foreach(n -> skip(n, "the reference has index $idx on this field (n₊ = $np, n₋ = $nm)"), names9)
        else
            Uinst = juliaqcd_field(Fi, workdir, "instanton")
            t0 = time()
            opi = impl_operator(Uinst; M0, mass=0.0)
            check_sign(names9[1], opi, oi, tol)
            sz = (Ni, 4, Li...)
            worst = 0.0
            chir = Float64[]
            for k in axes(Z, 2)
                v = reshape(Z[:, k], sz)
                worst = max(worst, norm(impl_apply(opi, v)) / ρ)
                push!(chir, real(dot(Z[:, k], oi.G5 * Z[:, k])))
            end
            record(names9[2], worst <= tolD,
                @sprintf("%d modes, chirality %s; max |D v|/ρ = %.1e", size(Z, 2),
                    join((@sprintf("%+.0f", c) for c in chir), " "), worst);
                max_residual=worst, tolerance=tolD, n_plus=np, n_minus=nm, index=idx,
                clover_charge=Qc)
            ψ = randn(rng, ComplexF64, sz)
            e = relnorm(impl_apply(opi, ψ), OR.apply_overlap(oi, ψ))
            record(names9[3], e <= tolD, @sprintf("relative difference %.1e; %.0f s", e, time() - t0);
                relative_difference=e, tolerance=tolD)
        end
    end

    ok = all(r -> r[2], RESULTS)
    println(@sprintf("%s (%.0f s)", ok ? "ALL PASS" : "SOME CHECKS FAILED", time() - t_start))
    return ok
end

exit(run_with_report(main, ARGS, "check_overlap") ? 0 : 1)
