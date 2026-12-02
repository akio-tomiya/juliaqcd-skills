# Checks that pure-gauge HMC with a plaquette + rectangle action (Iwasaki,
# tree-level Symanzik, DBW2, or a given c1) is correct on a small lattice,
# before a production run with hmc_puregauge.jl action=... Each check prints
# PASS or FAIL; exit code 1 on any FAIL. json=<path> also writes every
# check, with its numbers, to a JSON file (CheckReport.jl in juliaqcd-extend).
#
#   julia --project=ENV check_hmc_improved.jl action=iwasaki colors=3 lattice=4,4,4,4
#   julia --project=ENV check_hmc_improved.jl action=rectangle c1=-0.2 beta=3.0
#
# Action (common.jl, the same code as hmc_puregauge.jl):
#   S = β Σ_x [c0 Σ_{μ<ν} (1 - Re tr P/N) + c1 Σ_{μ<ν, both orientations} (1 - Re tr R/N)],
#   c0 = 1 - 8 c1.
# Optional: beta=<β> (default: an intermediate β per action, scaled with
# N²/9; required for action=rectangle), ntraj=400 (HMC trajectories of the
# known-value run), therm=50, sweeps=2000 (reference Metropolis sweeps; the
# first fifth is dropped), hb_sweeps=500 (Gaugefields heat bath), steps=20
# (MD steps per unit trajectory; 4^4 SU(3) accepts 0.85 to 0.98), seed=1234,
# workdir=<tmp dir>, mutation=<name> (deliberately broken variants for
# selftest_hmc_improved.jl). Every extent must be at least 3.
# The reference series is saved in workdir and reused by a later call with
# the same workdir and parameters (the self-test does this).
# About 5 minutes on one core and 1.5 GB of memory for 4^4 SU(3) (the
# reference Metropolis takes about 2 of them). Not on a laptop.
#
# Checks:
#  1. action value: -Re(evaluate_GaugeAction)/N + constant equals S of the
#     plain-array implementation (LatticeReference.jl in juliaqcd-measure) on
#     a hot and on a thermalized configuration, and the plaquette and
#     rectangle measured by JuliaQCD equal the reference ones
#  2. c1 = 0 reproduces the Wilson action: same seed, same ΔH and plaquette,
#     trajectory by trajectory
#  3. reversibility: integrating +τ then -τ returns U and H
#  4. rms ΔH ∝ δτ² (QPQ); a force that is not the gradient of the action
#     breaks this
#  5. every link stays in SU(N)
#  6. <exp(-ΔH)> = 1 at the intermediate β
#  7. β = 0: <P> = 0 and <R> = 0
#  8. known value: <P> and <R> from HMC equal those of an independent
#     single-link Metropolis on plain arrays (LatticeReference.jl) for the
#     same action and β, within 4σ (Γ method)
#  9. the general-action heat bath of Gaugefields (heatbath_updater(U, action))
#     with the same action gives the same <P> and <R> as the reference

import JACC
JACC.@init_backend
using Gaugefields
using LinearAlgebra
using Random
using Printf
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(@__DIR__, "stats.jl"))
include(joinpath(@__DIR__, "..", "..", "juliaqcd-extend", "scripts", "GaugeGroups.jl"))
using .GaugeGroups
include(joinpath(@__DIR__, "..", "..", "juliaqcd-extend", "scripts", "CheckReport.jl"))
using .CheckReport
include(joinpath(@__DIR__, "..", "..", "juliaqcd-measure", "scripts", "LatticeReference.jl"))
import .LatticeReference as LR

const RESULTS = Tuple{String,Bool,String}[]

# Intermediate β for SU(3) on 4^4 (<P> about 0.6); scaled with N²/9 for SU(N).
const DEFAULT_BETA_SU3 = Dict("iwasaki" => 2.2, "symanzik" => 4.0, "dbw2" => 0.75)

# Deliberately broken variants, used only by selftest_hmc_improved.jl:
#   one_orientation  only the 2×1 rectangles (long side along the first
#                    direction of the plane), not the 1×2 ones
#   c0_one           plaquette coefficient 1 instead of c0 = 1 - 8 c1
#   c1_sign          rectangle coefficient with the wrong sign
#   c1_half          a consistent action with the wrong c1 (c1/2, c0 = 1 - 4 c1)
#   sigma_only       momenta of width √2 with the kinetic term p²/2: the
#                    action is right, the chain samples β/2
const MUTATION = Ref("none")

function action_for(U, beta, c1)
    m = MUTATION[]
    m in ("none", "sigma_only") && return improved_action(U, beta, c1)
    m == "c1_half" && return improved_action(U, beta, c1 / 2)
    dim = length(U)
    c0 = m == "c0_one" ? 1.0 : 1 - 8c1
    action = GaugeAction(U)
    plaq = make_loops_fromname("plaquette", Dim=dim)
    append!(plaq, plaq')
    push!(action, beta * c0 / 2, plaq)
    rect = make_loops_fromname("rectangular", Dim=dim)
    m == "one_orientation" && (rect = rect[2:2:end])
    append!(rect, rect')
    push!(action, (m == "c1_sign" ? -1 : 1) * beta * c1 / 2, rect)
    return action
end

sigma_for() = MUTATION[] == "sigma_only" ? sqrt(2.0) : 1.0

make_md(U, beta, c1; steps, tau=1.0) =
    md_driver(U, action_for(U, beta, c1); steps, trajectory_length=tau, integrator=QPQ())

function record(name, ok, detail; values...)
    push!(RESULTS, (name, ok, detail))
    record_check!(name, ok, detail; values...)
    println("  ", ok ? "PASS" : "FAIL", "  ", rpad(name, 56), detail)
    flush(stdout)
end

new_field(lattice, colors, start, seed) =
    gauge_configuration(lattice; colors, start, seed, process_grid=ntuple(_ -> 1, length(lattice)))

"HMC chain; plaquette, rectangle, and exp(-ΔH) after `therm`."
function chain(lattice, colors, beta, c1; start=:hot, ntraj, therm, steps, seed)
    U = new_field(lattice, colors, start, seed)
    md = make_md(U, beta, c1; steps)
    rmeter = rectangle_meter(U, lattice)
    p = gauge_momenta(U)
    old_U = copy_configuration(U)
    plaq, rect, emdH = Float64[], Float64[], Float64[]
    acc = 0
    for k in 1:ntraj
        r = hmc_trajectory!(U, p, old_U, md, seed, k; sigma=sigma_for())
        if k > therm
            push!(plaq, measure_plaquette(U))
            push!(rect, rmeter(U))
            push!(emdH, exp(-r.dH))
            acc += r.accepted
        end
    end
    return (; U, plaq, rect, emdH, acceptance=acc / (ntraj - therm))
end

"Reference Metropolis chain on plain arrays, from a cold start; cached in `workdir`."
function reference_chain(workdir, lattice, colors, beta, c1, sweeps, seed)
    file = joinpath(workdir, "reference_" * join(lattice, "x") * "_N$(colors)_b$(beta)_c1$(c1)_s$(sweeps)_$(seed).txt")
    if isfile(file)
        lines = readlines(file)
        println("  (reference series read from ", file, ")")
        return (plaq=parse.(Float64, split(lines[1], ',')), rect=parse.(Float64, split(lines[2], ',')),
            acceptance=parse(Float64, lines[3]))
    end
    rng = Xoshiro(seed)
    U = LR.cold_field(lattice, colors)
    plaq, rect = Float64[], Float64[]
    acc = 0.0
    width = 0.25 * sqrt(3 / colors)
    for k in 1:sweeps
        a = LR.metropolis_sweep!(U, beta, c1, rng; width)
        if k > sweeps ÷ 5
            push!(plaq, LR.plaquette(U))
            push!(rect, LR.rectangle(U))
            acc += a
        end
    end
    acceptance = acc / length(plaq)
    write(file, join(plaq, ',') * "\n" * join(rect, ',') * "\n" * string(acceptance) * "\n")
    return (; plaq, rect, acceptance)
end

"Deviation of two Γ-method estimates in units of their combined error."
function compare(a, b)
    ga, gb = gamma_method(a), gamma_method(b)
    s = sqrt(ga.error^2 + gb.error^2)
    return (; a=ga, b=gb, sigma=abs(ga.mean - gb.mean) / s, combined=s)
end

function main(args)
    a = parse_args(args)
    check_keys(a, ("action", "beta", "c1", "colors", "hb_sweeps", "json", "lattice", "mutation", "ntraj",
        "seed", "steps", "sweeps", "therm", "workdir"))
    name = getarg(a, "action", "iwasaki")
    name == "wilson" && error("action=wilson: use check_hmc.jl, which has the Wilson known values")
    c1 = action_c1(name, haskey(a, "c1") ? parse(Float64, a["c1"]) : nothing)
    c0 = 1 - 8c1
    colors = getarg(a, "colors", 3)
    N = colors
    lattice = getarg(a, "lattice", (4, 4, 4, 4))
    all(>=(3), lattice) || error("every extent must be at least 3 for the rectangles")
    haskey(a, "beta") || haskey(DEFAULT_BETA_SU3, name) || error("action=$name needs beta=")
    beta = getarg(a, "beta", haskey(DEFAULT_BETA_SU3, name) ? round(DEFAULT_BETA_SU3[name] * N^2 / 9; digits=4) : 0.0)
    ntraj = getarg(a, "ntraj", 400)
    therm = getarg(a, "therm", 50)
    sweeps = getarg(a, "sweeps", 2000)
    hb_sweeps = getarg(a, "hb_sweeps", 500)
    seed = getarg(a, "seed", 1234)
    workdir = mkpath(getarg(a, "workdir", mktempdir()))
    MUTATION[] = getarg(a, "mutation", "none")
    MUTATION[] == "none" || println("!! mutation = ", MUTATION[], " (deliberately broken)")
    G = SU(N)
    d = length(lattice)
    V = prod(lattice)
    nP, nR = V * d * (d - 1) ÷ 2, V * d * (d - 1)
    steps = getarg(a, "steps", 20)
    println("== check_hmc_improved: ", ACTION_NAMES[name], ", c0 = ", c0, ", c1 = ", c1, ", SU($N), lattice ",
        join(lattice, "x"), ", β = ", beta, ", ", steps, " MD steps")

    # 1. action value against the plain-array implementation
    hot = new_field(lattice, N, :hot, seed + 1)
    base = chain(lattice, N, beta, c1; ntraj=30, therm=29, steps, seed)
    U0 = base.U
    rmeter = rectangle_meter(U0, lattice)
    worst = 0.0
    meas = 0.0
    svals = Float64[]
    for (i, U) in enumerate((hot, U0))
        S_jq = -real(evaluate_GaugeAction(action_for(U, beta, c1), U)) / N + beta * (c0 * nP + c1 * nR)
        Ur = LR.from_host(host_links(U, joinpath(workdir, "act$i.jld2")))
        S_ref = LR.rectangle_action(Ur, beta, c1)
        push!(svals, S_ref)
        worst = max(worst, abs(S_jq - S_ref) / abs(S_ref))
        meas = max(meas, abs(measure_plaquette(U) - LR.plaquette(Ur)), abs(rmeter(U) - LR.rectangle(Ur)))
    end
    record("action value = plain-array reference", worst < 1e-10 && meas < 1e-12,
        @sprintf("max relative |ΔS| = %.1e (S = %.1f, %.1f), max |Δ<P>|, |Δ<R>| = %.1e", worst, svals..., meas);
        max_relative_dS=worst, tolerance=1e-10, S_reference=svals, max_dP_dR=meas, tolerance_measurement=1e-12)

    # 2. c1 = 0 is the Wilson action
    beta_w = 0.63 * N^2
    dHs = Float64[]
    plaqs = Float64[]
    for builder in (U -> action_for(U, beta_w, 0.0), U -> wilson_action(U, beta_w))
        U = new_field(lattice, N, :hot, seed + 2)
        md = md_driver(U, builder(U); steps=20, trajectory_length=1.0, integrator=QPQ())
        p = gauge_momenta(U)
        old_U = copy_configuration(U)
        for k in 1:10
            r = hmc_trajectory!(U, p, old_U, md, seed + 2, k)
            push!(dHs, r.dH)
            push!(plaqs, measure_plaquette(U))
        end
    end
    ddH = maximum(abs, dHs[1:10] - dHs[11:20])
    dP = maximum(abs, plaqs[1:10] - plaqs[11:20])
    record("c1 = 0 reproduces the Wilson action", ddH < 1e-10 && dP < 1e-12,
        @sprintf("10 trajectories at β = %.2f: max |ΔH - ΔH_Wilson| = %.1e, max |P - P_Wilson| = %.1e", beta_w, ddH, dP);
        max_ddH=ddH, tolerance_dH=1e-10, max_dP=dP, tolerance_P=1e-12)

    # 3. reversibility
    md_f = make_md(U0, beta, c1; steps, tau=1.0)
    md_b = make_md(U0, beta, c1; steps, tau=-1.0)
    U = copy_configuration(U0)
    p = gauge_momenta(U)
    gaussian_momenta!(p; sigma=sigma_for(), seed=7, sweep=0)
    links0 = host_links(U, joinpath(workdir, "rev0.jld2"))
    rf = md_trajectory!(U, p, md_f)
    rb = md_trajectory!(U, p, md_b)
    links1 = host_links(U, joinpath(workdir, "rev1.jld2"))
    dU = maximum(maximum(abs, l1 - l0) for (l0, l1) in zip(links0, links1))
    dHsum = abs(rf.delta_hamiltonian + rb.delta_hamiltonian)
    record("reversibility", dU < 1e-10 && dHsum < 1e-8 * abs(rf.initial_hamiltonian),
        @sprintf("max|ΔU| = %.1e, |ΔH(+τ) + ΔH(-τ)| = %.1e", dU, dHsum);
        max_dU=dU, max_dU_tolerance=1e-10, dH_sum=dHsum, dH_sum_tolerance=1e-8 * abs(rf.initial_hamiltonian))

    # 4. ΔH scaling (as in check_hmc.jl)
    stepslist = steps .* (1, 2, 4, 8)  # 20 to 160 by default, as check_hmc.jl
    rms = Float64[]
    for s in stepslist
        md = make_md(U0, beta, c1; steps=s)
        acc2 = 0.0
        for m in 1:4
            U = copy_configuration(U0)
            gaussian_momenta!(p; sigma=sigma_for(), seed=7, sweep=m)
            acc2 += md_trajectory!(U, p, md).delta_hamiltonian^2
        end
        push!(rms, sqrt(acc2 / 4))
    end
    x = log.(1.0 ./ collect(stepslist))[end-2:end]
    y = log.(rms)[end-2:end]
    slope = sum((x .- sum(x) / 3) .* (y .- sum(y) / 3)) / sum(abs2, x .- sum(x) / 3)
    record("rms ΔH ∝ δτ²", 1.8 < slope < 2.2,
        @sprintf("slope %.3f from rms ΔH = %s", slope, join((@sprintf("%.2e", v) for v in rms), ", "));
        slope=slope, slope_range=[1.8, 2.2], steps=collect(stepslist), rms_dH=rms)

    # 5, 6, 8. intermediate β run
    mid = chain(lattice, N, beta, c1; ntraj, therm, steps, seed=seed + 10)
    links = host_links(mid.U, joinpath(workdir, "mid.jld2"))
    worst = 0.0
    for l in links
        for idx in CartesianIndices(size(l)[3:end])
            r = ingroup_residual(G, l[:, :, idx])
            worst = max(worst, r.unitarity, r.determinant)
        end
    end
    record("links in SU($N) after $ntraj trajectories", worst < 1e-10, @sprintf("max residual %.1e", worst);
        max_residual=worst, tolerance=1e-10)
    e = gamma_method(mid.emdH)
    record("<exp(-ΔH)> = 1 at β = $beta", abs(e.mean - 1) < 4e.error,
        @sprintf("%.4f ± %.4f, acceptance %.2f", e.mean, e.error, mid.acceptance);
        mean=e.mean, error=e.error, expected=1.0, max_sigma=4, acceptance=mid.acceptance)

    # 7. β = 0
    zero = chain(lattice, N, 0.0, c1; ntraj=300, therm=50, steps=10, seed=seed + 20)
    z = gamma_method(zero.plaq)
    zr = gamma_method(zero.rect)
    record("β = 0: <P> = 0 and <R> = 0", abs(z.mean) < 4z.error && abs(zr.mean) < 4zr.error,
        @sprintf("<P> = %.5f ± %.5f, <R> = %.5f ± %.5f", z.mean, z.error, zr.mean, zr.error);
        P=z.mean, P_error=z.error, R=zr.mean, R_error=zr.error, expected=0.0, max_sigma=4)

    # 8. known value from the independent Metropolis
    t = @elapsed ref = reference_chain(workdir, lattice, N, beta, c1, sweeps, seed + 30)
    cp = compare(mid.plaq, ref.plaq)
    cr = compare(mid.rect, ref.rect)
    record("<P>, <R> of HMC = plain-array Metropolis", cp.sigma < 4 && cr.sigma < 4,
        @sprintf("<P> %.5f ± %.5f vs %.5f ± %.5f (%.1fσ), <R> %.5f ± %.5f vs %.5f ± %.5f (%.1fσ)",
            cp.a.mean, cp.a.error, cp.b.mean, cp.b.error, cp.sigma, cr.a.mean, cr.a.error, cr.b.mean, cr.b.error, cr.sigma);
        beta=beta, c1=c1, P_hmc=cp.a.mean, P_hmc_error=cp.a.error, P_reference=cp.b.mean, P_reference_error=cp.b.error,
        P_sigma=cp.sigma, R_hmc=cr.a.mean, R_hmc_error=cr.a.error, R_reference=cr.b.mean, R_reference_error=cr.b.error,
        R_sigma=cr.sigma, max_sigma=4, tau_int_hmc=[cp.a.tau_int, cr.a.tau_int], tau_int_reference=[cp.b.tau_int, cr.b.tau_int],
        reference_sweeps=sweeps, reference_acceptance=ref.acceptance, reference_seconds=t)

    # 9. heat bath of Gaugefields with the same action
    U = new_field(lattice, N, :cold, seed + 40)
    # The automatic site coloring needs a lattice where rectangles of the same
    # color do not touch; on 3^4 there is none, and Gaugefields asks for the
    # (slow, exact) sequential order instead.
    coloring = :auto
    hb = try
        heatbath_updater(U, action_for(U, beta, c1); seed=seed + 40)
    catch err
        err isa ArgumentError || rethrow()
        coloring = :sequential
        heatbath_updater(U, action_for(U, beta, c1); seed=seed + 40, coloring)
    end
    hplaq, hrect = Float64[], Float64[]
    for k in 1:hb_sweeps
        heatbath!(U, hb)
        if k > hb_sweeps ÷ 5
            push!(hplaq, measure_plaquette(U))
            push!(hrect, rmeter(U))
        end
    end
    hp = compare(hplaq, ref.plaq)
    hr = compare(hrect, ref.rect)
    record("<P>, <R> of the Gaugefields heat bath = Metropolis", hp.sigma < 4 && hr.sigma < 4,
        @sprintf("<P> %.5f ± %.5f (%.1fσ), <R> %.5f ± %.5f (%.1fσ), %d sweeps, coloring %s",
            hp.a.mean, hp.a.error, hp.sigma, hr.a.mean, hr.a.error, hr.sigma, hb_sweeps, coloring);
        P_heatbath=hp.a.mean, P_heatbath_error=hp.a.error, P_sigma=hp.sigma, R_heatbath=hr.a.mean,
        R_heatbath_error=hr.a.error, R_sigma=hr.sigma, max_sigma=4, sweeps=hb_sweeps, coloring=coloring)

    ok = all(r -> r[2], RESULTS)
    println(ok ? "ALL PASS" : "SOME CHECKS FAILED")
    return ok
end

exit(run_with_report(main, ARGS, "check_hmc_improved") ? 0 : 1)
