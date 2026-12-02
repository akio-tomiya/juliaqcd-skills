# Checks that HMC with one-link staggered fermions is correct on a small
# lattice, before any production run: nf = 4 (no rooting) or nf = 2, 1
# (RHMC). Each check prints PASS or FAIL; exit code 1 on any FAIL.
# json=<path> also writes every check, with its numbers, to a JSON file
# (CheckReport.jl in juliaqcd-extend).
# Run check_staggered.jl in juliaqcd-measure first: it tests the operator D
# itself against the reference.
#
#   julia --project=ENV check_hmc_staggered.jl colors=3 lattice=4,4,4,4 mass=0.1 nf=4
#   julia --project=ENV check_hmc_staggered.jl colors=3 lattice=4,4,4,4 mass=0.1 nf=2
#
# The checks choose their own β; mass and nf select the code path to test
# (use the production values). Optional: ntraj=80, therm=20, seed=1234,
# workdir=<tmp dir>, mutation=<name> (deliberately broken variants for
# selftest_hmc_staggered.jl). Four dimensions, even extents.
#
# Cost on one core, SU(3) 4^4, m = 0.1: nf = 4 about 2.3 minutes, nf = 2
# about 2.5 minutes, 1.8 GB (compilation included). Smaller masses need
# more MD steps (check 8) and more solver iterations.
#
# The oracle is FermionReference.jl (plain arrays): D on the same links, the
# dense matrix M = D†D and its eigen-decomposition for the exact powers M^p.
# Checks:
#  1. heat bath: ξ has unit variance per complex component; φ equals the
#     reference, P_e D† ξ (nf = 4: zero on odd sites; to the solver
#     tolerance, since LatticeDiracOperators computes it as D† D†⁻¹ P_e D† ξ)
#     or M^{nf/16} ξ (RHMC, to the accuracy of the rational approximation)
#  2. heat bath, nf = 4: <S_F> over 20 draws = N V/2 (S_F is a sum of N V/2
#     unit Gaussians squared); RHMC: S_F right after the heat bath = |ξ|²
#  3. S_F = φ† M^{−p} φ of the reference, p = 1 (nf = 4) or nf/8 (RHMC)
#  4. (RHMC) LatticeDiracOperators' rational functions r₊ ≈ x^{nf/16},
#     r₋ ≈ x^{−nf/16} (action, heat bath) and r_MD ≈ x^{−nf/8} (force) on the
#     eigenvalues of M: the spectrum lies inside their range [0.0004, 64],
#     relative errors ≤ 1e-8 (action) and ≤ 1e-4 (force)
#  5. the MD force equals the derivative of S_F along a random direction,
#     dS/dε = −P·F (U → exp(εP) U), from central differences at ε = 1e-3 and
#     5e-4 with Richardson extrapolation, solver at eps_CG = 1e-22
#  6. (nf = 4) m → ∞: |F| ∝ m⁻² (masses 16, 32, 64)
#  7. reversibility: +τ then −τ returns U and H to the solver tolerance
#  8. rms ΔH ∝ δτ² for the Sexton–Weingarten integrator, from the first
#     step count (4, 8, 16, …) with rms ΔH < 0.5 and the next two
#  9. a short chain at that step count (at least 10): <exp(−ΔH)> = 1, and
#     the links stay in SU(N)

import JACC
JACC.@init_backend
using Gaugefields
using LinearAlgebra
using Printf
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "stats.jl"))
include(joinpath(@__DIR__, "staggered_hmc.jl"))
include(joinpath(@__DIR__, "..", "..", "juliaqcd-extend", "scripts", "GaugeGroups.jl"))
using .GaugeGroups
include(joinpath(@__DIR__, "..", "..", "juliaqcd-extend", "scripts", "CheckReport.jl"))
using .CheckReport
include(joinpath(@__DIR__, "..", "..", "juliaqcd-measure", "scripts", "LatticeReference.jl"))
import .LatticeReference as LR
include(joinpath(@__DIR__, "..", "..", "juliaqcd-measure", "scripts", "FermionReference.jl"))
import .FermionReference as FR

const RESULTS = Tuple{String,Bool,String}[]

# Deliberately broken variants, used only by selftest_hmc_staggered.jl:
#   force_mass  the MD force uses the mass ·1.05 while the action uses m
#   force_nf    (RHMC) the MD force is that of another nf (2 ↔ 1)
#   phi_full    (nf = 4) the heat bath sets φ = D† ξ on all sites, without
#               the even-site projection (the weight of nf = 8)
const MUTATION = Ref("none")

function record(name, ok, detail; values...)
    push!(RESULTS, (name, ok, detail))
    record_check!(name, ok, detail; values...)
    println("  ", ok ? "PASS" : "FAIL", "  ", rpad(name, 52), detail)
    flush(stdout)
end

function setup(U, o; mass=o.mass, eps_cg=1e-14)
    fm = MUTATION[] == "force_mass" ? 1.05mass : mass
    fnf = MUTATION[] == "force_nf" ? (o.nf == 2 ? 1 : 2) : o.nf
    staggered_setup(U; mass, o.nf, eps_cg, force_mass=fm, force_nf=fnf)
end

function refresh!(f, U, seed, k)
    refresh_staggered_phi!(f, U, seed, k)
    if MUTATION[] == "phi_full" && f.nf == 4
        xi = staggered_noise!(similar(f.phi), seed, k)
        mul!(f.phi, f.fa.diracoperator(U)', xi)
    end
    return f
end

new_field(lattice, colors, start, seed) = gauge_configuration(lattice; colors, start, seed, process_grid=(1, 1, 1, 1))

"r(x) = α₀ + Σ α_i / (x + β_i)."
rational(x, α0, α, β) = α0 + sum(α ./ (x .+ β))

"Maximum relative error of r against x^p over the points xs."
rational_error(xs, α0, α, β, p) = maximum(abs(rational(x, α0, α, β) / x^p - 1) for x in xs)

"Norm of a TA field, from the kinetic-energy product."
tanorm(F) = sqrt(real(F * F))

"""
MD force and the derivative of S_F along the momenta P: central differences
at ε and ε/2, combined by Richardson extrapolation (error O(ε⁴)).
"""
function force_vs_difference(f, U0, P, md; ε=1e-3)
    ws = Gaugefields.md_action_workspace(f.provider, U0)
    F = initialize_TA_Gaugefields(U0)
    Gaugefields.md_force!(F, f.provider, U0, ws)
    analytic = -real(P * F)
    function central(h)
        Up = copy_configuration(U0)
        Gaugefields.update_gaugefields!(Up, P, h, md)
        Um = copy_configuration(U0)
        Gaugefields.update_gaugefields!(Um, P, -h, md)
        return (staggered_action_value(f, Up) - staggered_action_value(f, Um)) / (2h)
    end
    d1 = central(ε)
    d2 = central(ε / 2)
    return analytic, (4d2 - d1) / 3, d2
end

function main(args)
    a = parse_args(args)
    check_keys(a, ("colors", "json", "lattice", "mass", "mutation", "nf", "ntraj", "seed", "therm", "workdir"))
    for key in ("mass", "nf")
        haskey(a, key) || error("$key=... is required (use the production value)")
    end
    colors = getarg(a, "colors", 3)
    lattice = getarg(a, "lattice", (4, 4, 4, 4))
    length(lattice) == 4 || error("four dimensions only")
    all(iseven, lattice) || error("staggered fermions need even lattice extents")
    o = (mass=getarg(a, "mass", 0.1), nf=getarg(a, "nf", 4))
    ntraj = getarg(a, "ntraj", 80)
    therm = getarg(a, "therm", 20)
    seed = getarg(a, "seed", 1234)
    workdir = mkpath(getarg(a, "workdir", mktempdir()))
    MUTATION[] = getarg(a, "mutation", "none")
    MUTATION[] == "none" || println("!! mutation = ", MUTATION[], " (deliberately broken)")
    N = colors
    beta = 0.63 * N^2
    V = prod(lattice)
    nf = o.nf
    rhmc = nf != 4
    p = nf == 4 ? 1.0 : nf / 8
    t_start = time()
    println("== check_hmc_staggered: SU($N), lattice ", join(lattice, "x"), ", β = ", beta,
        ", mass = ", o.mass, ", nf = ", nf, rhmc ? " (RHMC)" : "")

    U0 = new_field(lattice, N, :hot, seed)
    # Bring the hot field closer to β with a few pure-gauge trajectories.
    let md = md_driver(U0, wilson_action(U0, beta); steps=20, trajectory_length=1.0, integrator=QPQ()),
        pm = gauge_momenta(U0), old = copy_configuration(U0)
        for k in 1:10
            hmc_trajectory!(U0, pm, old, md, seed, k)
        end
    end
    f = setup(U0, o)

    # reference: D, M = D†D and its eigen-decomposition on the same links
    Vl = LR.from_host(host_links(U0, joinpath(workdir, "U.jld2")))
    sz = (N, 1, lattice...)
    Dref = FR.dense_matrix(v -> FR.apply_staggered(Vl, v; mass=o.mass), sz)
    Mref = Hermitian(Dref' * Dref)
    λ, W = eigen(Mref)
    Mpow(q) = W * Diagonal(λ .^ q) * W'
    even = [FR.staggered_epsilon(x) == 1 for c in 1:N, x in CartesianIndices(lattice)][:]

    # 1, 2. heat bath
    refresh!(f, U0, seed, 1)
    xi = fermion_array(staggered_noise!(similar(f.phi), seed, 1))[:]
    ncomp = N * V
    xi2 = sum(abs2, xi)
    record("|ξ|² / (N V) = 1", abs(xi2 / ncomp - 1) < 5 / sqrt(ncomp), @sprintf("%.4f (±%.4f)", xi2 / ncomp, 1 / sqrt(ncomp));
        ratio=xi2 / ncomp, expected=1.0, standard_deviation=1 / sqrt(ncomp), max_sigma=5)
    phi = fermion_array(f.phi)[:]
    if rhmc
        phiref = Mpow(nf / 16) * xi
        tolφ = 1e-8
        what = "M^$(nf)/16 ξ"
    else
        # LatticeDiracOperators solves D† η = P_e D† ξ and sets φ = D† η, so
        # φ equals P_e D† ξ, and vanishes on odd sites, to the solver tolerance.
        phiref = (Dref' * xi) .* even
        tolφ = 1e-6
        what = "P_e D† ξ"
    end
    dφ = norm(phi - phiref) / norm(phiref)
    odd = norm(phi .* .!even) / norm(phi)
    record("heat bath φ = $what of the reference", dφ < tolφ && (rhmc || odd < tolφ),
        @sprintf("relative difference %.1e%s", dφ, rhmc ? "" : @sprintf(", |φ_odd|/|φ| = %.1e", odd));
        relative_difference=dφ, tolerance=tolφ, odd_fraction=odd)
    S = staggered_action_value(f, U0)
    if rhmc
        record("S_F after the heat bath = |ξ|²", abs(S - xi2) < 1e-8 * xi2,
            @sprintf("S_F = %.10g, |ξ|² = %.10g", S, xi2); S_F=S, xi2=xi2, relative_tolerance=1e-8)
    else
        K = 20
        Ss = Float64[]
        for k in 1:K
            refresh!(f, U0, seed, 1000 + k)
            push!(Ss, staggered_action_value(f, U0))
        end
        dof = ncomp / 2
        mean = sum(Ss) / K
        err = 1 / sqrt(K * dof)
        record("<S_F> after the heat bath = N V / 2", abs(mean / dof - 1) < 5err,
            @sprintf("<S_F>/(N V/2) = %.4f ± %.4f over %d draws", mean / dof, err, K);
            ratio=mean / dof, expected=1.0, standard_deviation=err, max_sigma=5, draws=K)
        refresh!(f, U0, seed, 1)
        phi = fermion_array(f.phi)[:]
    end

    # 3. S_F against the reference
    S = staggered_action_value(f, U0)
    Sref = real(dot(phi, Mpow(-p) * phi))
    record("S_F = φ† M^(-$(nf == 4 ? 1 : "$nf/8")) φ of the reference", abs(S - Sref) < 1e-8 * abs(Sref),
        @sprintf("S_F = %.10g, reference %.10g", S, Sref); S_F=S, reference=Sref, relative_tolerance=1e-8)

    # 4. rational approximations
    tol_md = 1e-4
    if rhmc
        R = parentmodule(typeof(f.fa.rhmc_info_for_action))
        ra = f.fa.rhmc_info_for_action
        rm = f.fa.rhmc_info_for_MD
        e₊ = rational_error(λ, R.get_α0(ra), R.get_α(ra), R.get_β(ra), nf / 16)
        e₋ = rational_error(λ, R.get_α0_inverse(ra), R.get_α_inverse(ra), R.get_β_inverse(ra), -nf / 16)
        e_md = rational_error(λ, R.get_α0_inverse(rm), R.get_α_inverse(rm), R.get_β_inverse(rm), -nf / 8)
        inside = 0.0004 <= minimum(λ) && maximum(λ) <= 64
        tol_md = max(1e-4, 10e_md)
        record("rational approximations on the spectrum of M", inside && max(e₊, e₋) <= 1e-8 && e_md <= 1e-4,
            @sprintf("λ in [%.4f, %.3f]; errors r₊ %.1e, r₋ %.1e (%d poles), r_MD %.1e (%d poles)",
                minimum(λ), maximum(λ), e₊, e₋, R.get_order(ra), e_md, R.get_order(rm));
            lambda_min=minimum(λ), lambda_max=maximum(λ), range=[0.0004, 64], error_plus=e₊, error_minus=e₋,
            error_md=e_md, tolerance_action=1e-8, tolerance_md=1e-4)
    end

    # 5. force against a finite difference of the action (tight solver)
    md0 = md_driver(U0, wilson_action(U0, beta); steps=1)
    ffd = setup(U0, o; eps_cg=1e-22)
    refresh!(ffd, U0, seed, 1)
    P = gauge_momenta(U0)
    gaussian_momenta!(P; seed=11, sweep=0)
    an, fd, fd2 = force_vs_difference(ffd, U0, P, md0)
    rel = abs(an - fd) / abs(fd)
    tol_fd = rhmc ? max(1e-5, tol_md) : 1e-5
    record("force = finite difference of S_F", rel < tol_fd,
        @sprintf("−P·F = %.8g, dS/dε = %.8g (Richardson; central ε = 5e-4: %.8g), relative %.1e",
            an, fd, fd2, rel);
        analytic=an, finite_difference=fd, central_difference=fd2, relative_difference=rel, tolerance=tol_fd)

    # 6. heavy mass
    if !rhmc
        ms = (16.0, 32.0, 64.0)
        norms = Float64[]
        for mm in ms
            fm = setup(U0, o; mass=mm)
            refresh!(fm, U0, seed, 1)
            ws = Gaugefields.md_action_workspace(fm.provider, U0)
            Fm = initialize_TA_Gaugefields(U0)
            Gaugefields.md_force!(Fm, fm.provider, U0, ws)
            push!(norms, tanorm(Fm))
        end
        slope = log(norms[3] / norms[2]) / log(ms[3] / ms[2])
        record("m → ∞: |F| ∝ m⁻²", abs(slope + 2) < 0.1,
            @sprintf("slope %.3f; |F| = %s at m = %s", slope, join((@sprintf("%.2e", v) for v in norms), ", "),
                join(ms, ", ")); slope=slope, expected=-2.0, tolerance=0.1, masses=collect(ms), force_norms=norms)
    end

    # 7. reversibility (φ fixed)
    md_f = make_staggered_md(U0, beta, f; steps=10)
    md_b = make_staggered_md(U0, beta, f; steps=10, tau=-1.0)
    U = copy_configuration(U0)
    pm = gauge_momenta(U)
    gaussian_momenta!(pm; seed=7, sweep=0)
    l0 = host_links(U, joinpath(workdir, "r0.jld2"))
    rf = md_trajectory!(U, pm, md_f)
    rb = md_trajectory!(U, pm, md_b)
    dU = maximum(maximum(abs, x - y) for (x, y) in zip(l0, host_links(U, joinpath(workdir, "r1.jld2"))))
    dHs = abs(rf.delta_hamiltonian + rb.delta_hamiltonian)
    record("reversibility (to the solver tolerance)", dU < 1e-7 && dHs < 1e-8 * abs(rf.initial_hamiltonian),
        @sprintf("max|ΔU| = %.1e, |ΔH(+τ) + ΔH(-τ)| = %.1e", dU, dHs);
        max_dU=dU, max_dU_tolerance=1e-7, dH_sum=dHs, dH_sum_tolerance=1e-8 * abs(rf.initial_hamiltonian))

    # 8. ΔH scaling. Light masses make the fermion force stiff: coarse steps
    # are unstable (rms ΔH ≫ 1). The step count is doubled from 4 until
    # rms ΔH < 0.5, and the slope is fitted to that and the next two.
    stepslist = Int[]
    rms = Float64[]
    s = 4
    while true
        md = make_staggered_md(U0, beta, f; steps=s)
        acc = 0.0
        for k in 1:4
            U = copy_configuration(U0)
            gaussian_momenta!(pm; seed=7, sweep=k)
            acc += md_trajectory!(U, pm, md).delta_hamiltonian^2
        end
        push!(stepslist, s)
        push!(rms, sqrt(acc / 4))
        k0 = findfirst(<(0.5), rms)
        (k0 !== nothing && length(rms) - k0 >= 2) && break
        s >= 256 && break
        s *= 2
    end
    x = log.(1.0 ./ stepslist)[end-2:end]
    y = log.(rms)[end-2:end]
    slope = sum((x .- sum(x) / 3) .* (y .- sum(y) / 3)) / sum(abs2, x .- sum(x) / 3)
    record("rms ΔH ∝ δτ² with the fermion force", 1.8 < slope < 2.2,
        @sprintf("slope %.3f from rms ΔH = %s at %s steps", slope, join((@sprintf("%.2e", v) for v in rms), ", "),
            join(stepslist, ", "));
        slope=slope, slope_range=[1.8, 2.2], steps=stepslist, rms_dH=rms)
    chain_steps = max(10, stepslist[end-2])

    # 9. short chain
    U = copy_configuration(U0)
    md = make_staggered_md(U, beta, f; steps=chain_steps)
    old = copy_configuration(U)
    emdH = Float64[]
    nacc = 0
    t = @elapsed for k in 1:ntraj
        refresh!(f, U, seed, 100 + k)
        r = hmc_trajectory!(U, pm, old, md, seed, 100 + k)
        if k > therm
            push!(emdH, exp(-r.dH)); nacc += r.accepted
        end
    end
    e = gamma_method(emdH)
    record("<exp(-ΔH)> = 1", abs(e.mean - 1) < 4e.error,
        @sprintf("%.4f ± %.4f, acceptance %.2f, %d steps, %.2f s per trajectory", e.mean, e.error,
            nacc / (ntraj - therm), chain_steps, t / ntraj);
        mean=e.mean, error=e.error, expected=1.0, max_sigma=4, acceptance=nacc / (ntraj - therm), seconds_per_trajectory=t / ntraj)
    links = host_links(U, joinpath(workdir, "chain.jld2"))
    worst = 0.0
    for l in links, idx in CartesianIndices(size(l)[3:end])
        r = ingroup_residual(SU(N), l[:, :, idx])
        worst = max(worst, r.unitarity, r.determinant)
    end
    record("links in SU($N) after $ntraj trajectories", worst < 1e-10, @sprintf("max residual %.1e", worst);
        max_residual=worst, tolerance=1e-10)

    ok = all(r -> r[2], RESULTS)
    println(@sprintf("%s (%.0f s)", ok ? "ALL PASS" : "SOME CHECKS FAILED", time() - t_start))
    return ok
end

exit(run_with_report(main, ARGS, "check_hmc_staggered") ? 0 : 1)
