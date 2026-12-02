# Checks meson correlators on Nf = 2 configurations: generates two tiny
# ensembles with juliaqcd-generate/scripts/hmc_wilson.jl (plain Wilson, and
# Wilson–clover on stout-smeared links), reads them as measure_mesons.jl
# does, and tests that the valence operator of the measurement is the sea
# operator of the generation at the unitary point. Each check prints PASS or
# FAIL; exit code 1 on any FAIL. json=<path> also writes every check, with
# its numbers, to a JSON file (CheckReport.jl in juliaqcd-extend).
#
#   julia --project=ENV check_dynamical.jl colors=3 lattice=4,4,4,4
#
# Optional: kappa=0.12, csw=1.5, rho=0.1, smear_iterations=2 (the sea
# parameters of the second ensemble; the first has csw=0, rho=0), beta=5.5,
# ntraj=2, seed=1234, workdir=<tmp dir>, mutation=<name> (deliberately
# broken variants for selftest_dynamical.jl). Four dimensions only. With an
# existing workdir the ensembles in it are reused (the self-test does this).
#
# Cost: about 3 minutes and 2.3 GB on one core for SU(3) 4⁴, most of it
# compilation in four processes (this one, two runs of hmc_wilson.jl, one of
# measure_mesons.jl).
#
# The oracle is FermionReference.jl (plain arrays, Julia standard library),
# on links stout-smeared by LatticeReference.jl from the thin links in the
# checkpoint. Checks, for each ensemble on its last checkpoint:
#  1. the links the valence quarks see equal the links the sea quarks see
#     in the HMC (fermion_links! of fermion_hmc.jl)
#  2. the operator of the meson measurement applied to a random spinor equals
#     the operator of the HMC on the same configuration, entry by entry
#  3. (stout) the valence links equal the reference stout smearing of the
#     thin links
#  4. QCDMeasurements' 16 local meson correlators at two momenta equal the
#     reference propagators and contraction on the reference links, with the
#     sea κ and c_SW
#  5. (stout) measure_mesons.jl, run on the ensemble with the sea κ and c_SW,
#     says "unitary point" and writes correlators equal to the reference

import JACC
JACC.@init_backend
using Gaugefields
using Printf
using Random
import TOML
include(joinpath(@__DIR__, "measure_common.jl"))
include(joinpath(@__DIR__, "fermion_common.jl"))
include(joinpath(@__DIR__, "..", "..", "juliaqcd-generate", "scripts", "fermion_hmc.jl"))
include(joinpath(@__DIR__, "LatticeReference.jl"))
import .LatticeReference as LR
include(joinpath(@__DIR__, "FermionReference.jl"))
import .FermionReference as FR
include(joinpath(@__DIR__, "..", "..", "juliaqcd-extend", "scripts", "CheckReport.jl"))
using .CheckReport

const HMC = joinpath(@__DIR__, "..", "..", "juliaqcd-generate", "scripts", "hmc_wilson.jl")
const MEASURE = joinpath(@__DIR__, "measure_mesons.jl")
const RESULTS = Tuple{String,Bool,String}[]

# Deliberately broken variants, used only by selftest_dynamical.jl:
#   no_smearing    the measurement uses the thin links of a run generated
#                  with stout smearing (also passed to measure_mesons.jl as rho=0)
#   kappa_valence  the measurement uses κ 1% above the sea κ
const MUTATION = Ref("none")

function record(name, ok, detail; values...)
    push!(RESULTS, (name, ok, detail))
    record_check!(name, ok, detail; values...)
    println("  ", ok ? "PASS" : "FAIL", "  ", rpad(name, 58), detail)
    flush(stdout)
end

"Valence parameters: the sea parameters of `meta`, through the variant under test."
function valence(meta)
    κ = Float64(meta["kappa"])
    rho = Float64(meta["rho"])
    return (κ=MUTATION[] == "kappa_valence" ? 1.01κ : κ, cSW=Float64(meta["csw"]),
        rho=MUTATION[] == "no_smearing" ? 0.0 : rho, smear_iterations=Int(meta["smear_iterations"]))
end

"Run hmc_wilson.jl into `out`, unless `out` already holds a finished run."
function generate(out, args, log)
    isfile(joinpath(out, "state.toml")) && return "reused"
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) $HMC out=$out $args`
    t = @elapsed run(pipeline(cmd; stdout=log, stderr=log))
    return @sprintf("generated in %.0f s", t)
end

function reference_stout(F, rho, n)
    V = F
    for _ in 1:n
        V = LR.apply(LR.combine((rho,), (LR.flow_force(V),)), V)
    end
    return V
end

relerr(a, b) = maximum(abs.(a .- b)) / maximum(abs.(b))
maxdiff(a, b) = maximum(maximum(abs.(x .- y)) for (x, y) in zip(a, b))

"D ψ with a JuliaQCD operator `D` that is already evaluated on its links."
function apply_op(D, x, ψ)
    y = similar(x)
    set_fermion!(x, ψ)
    mul!(y, D, x)
    return get_fermion(y)
end

"Correlators of measure_mesons.jl for trajectory `traj`: Dict channel => vector over Δt (momentum 0)."
function read_mesons(dir, traj, L4)
    out = Dict{String,Vector{ComplexF64}}()
    for l in readlines(joinpath(dir, "mesons.csv"))[2:end]
        f = split(l, ',')
        parse(Int, f[1]) == traj && f[3:5] == ["0", "0", "0"] || continue
        v = get!(out, f[2], zeros(ComplexF64, L4))
        v[parse(Int, f[6])+1] = complex(parse(Float64, f[7]), parse(Float64, f[8]))
    end
    return out
end

function read_source(dir, traj)
    for l in readlines(joinpath(dir, "solver.csv"))[2:end]
        f = split(l, ',')
        parse(Int, f[1]) == traj && return Tuple(parse.(Int, f[2:5]))
    end
    error("trajectory $traj not in $dir/solver.csv")
end

function main(args)
    a = parse_args(args)
    check_keys(a, ("beta", "colors", "csw", "json", "kappa", "lattice", "mutation", "ntraj", "rho", "seed",
        "smear_iterations", "workdir"))
    N = getarg(a, "colors", 3)
    L = getarg(a, "lattice", (4, 4, 4, 4))
    length(L) == 4 || error("four dimensions only")
    κ = getarg(a, "kappa", 0.12)
    csw = getarg(a, "csw", 1.5)
    rho = getarg(a, "rho", 0.1)
    iters = getarg(a, "smear_iterations", 2)
    beta = getarg(a, "beta", 5.5)
    ntraj = getarg(a, "ntraj", 2)
    seed = getarg(a, "seed", 1234)
    workdir = mkpath(getarg(a, "workdir", mktempdir()))
    MUTATION[] = getarg(a, "mutation", "none")
    MUTATION[] == "none" || println("!! mutation = ", MUTATION[], " (deliberately broken)")
    rng = Xoshiro(seed)
    t_start = time()
    println("== check_dynamical: SU($N), lattice ", join(L, "x"), ", β = $beta, κ = $κ; ",
        "ensembles: Wilson, and clover c_SW = $csw on stout ρ = $rho × $iters; work folder $workdir")

    cases = (("Wilson", 0.0, 0.0), ("clover + stout", csw, rho))
    moms = [(0, 0, 0), (1, 0, 0)]
    for (tag, c, r) in cases
        stout = r > 0
        run = joinpath(workdir, stout ? "nf2_clover_stout" : "nf2_wilson")
        hmcargs = ["colors=$N", "lattice=" * join(L, ','), "beta=$beta", "kappa=$κ", "csw=$c", "rho=$r",
            "smear_iterations=$iters", "ntraj=$ntraj", "steps=5", "save_every=1", "q_every=0",
            "seed=$seed", "start=hot"]
        how = open(io -> generate(run, hmcargs, io), joinpath(workdir, "hmc_" * basename(run) * ".log"), "a")
        meta = TOML.parsefile(joinpath(run, "meta.toml"))
        trajs, files = checkpoints(run)
        traj = trajs[end]
        println("-- $tag: $run ($how), checkpoint of trajectory $traj")

        # read the configuration as measure_mesons.jl does
        U = gauge_configuration(L; colors=N, start=:cold, process_grid=(1, 1, 1, 1))
        load_configuration!(U, files[end])

        # generation side (fermion_hmc.jl, with the sea parameters of meta.toml)
        f = fermion_setup(U; kappa=meta["kappa"], csw=meta["csw"], rho=meta["rho"],
            smear_iterations=meta["smear_iterations"])
        Vg = fermion_links!(f, U)
        Dg = f.fa.diracoperator(Vg)

        # measure_mesons.jl on the stout ensemble, at the sea κ and c_SW
        src = (2, 1, 3, 2)
        mdir = ""
        mout = ""
        if stout
            v = valence(meta)
            name = "check_$(MUTATION[])_$(getpid())"
            cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) $MEASURE run=$run kappa=$(v.κ) csw=$(v.cSW) name=$name`
            MUTATION[] == "no_smearing" && (cmd = `$cmd rho=0`)
            mout = read(ignorestatus(cmd), String)
            mdir = joinpath(run, "measure", "mesons_" * name)
            src = isfile(joinpath(mdir, "solver.csv")) ? read_source(mdir, traj) : src
        end

        # measurement side (measure_mesons.jl: measurement_links, meson_measurement)
        v = valence(meta)
        Vm = measurement_links(U, stout_smearing(U; v.rho, v.smear_iterations))
        m = meson_measurement(Vm; κ=v.κ, cSW=v.cSW, momenta=moms, source=src)
        Dm = m.first_quark.D(Vm)

        # 1. links
        hm = host_links(Vm, joinpath(workdir, "Vm.jld2"))
        hg = host_links(Vg, joinpath(workdir, "Vg.jld2"))
        d = maxdiff(hm, hg)
        record("$tag: valence links = sea links", d <= 1e-14,
            @sprintf("max difference %.1e%s", d, stout ? " (stout ρ = $(meta["rho"]) × $(meta["smear_iterations"]) in the HMC)" : "");
            max_difference=d, tolerance=1e-14)

        # 2. operators
        ψ = randn(rng, ComplexF64, N, 4, L...)
        e = relerr(apply_op(Dm, fermion_field(Vm), ψ), apply_op(Dg, similar(f.phi), ψ))
        record("$tag: measurement D ψ = generation D ψ", e <= 1e-13,
            @sprintf("relative difference %.1e (valence κ = %g, c_SW = %g; sea κ = %g, c_SW = %g)",
                e, v.κ, v.cSW, meta["kappa"], meta["csw"]);
            relative_difference=e, tolerance=1e-13, valence_kappa=v.κ, sea_kappa=meta["kappa"])

        # 3. stout links against the reference
        thin = LR.from_host(host_links(U, joinpath(workdir, "U.jld2")))
        Vref = stout ? reference_stout(thin, meta["rho"], meta["smear_iterations"]) : thin
        if stout
            d = maxdiff(LR.to_host(Vref), hm)
            record("$tag: valence links = reference stout", d <= 1e-12, @sprintf("max difference %.1e", d);
                max_difference=d, tolerance=1e-12)
        end

        # 4. mesons against the reference, at the sea parameters
        t0 = time()
        S, res = FR.point_propagator(Vref, src; κ=meta["kappa"], cSW=meta["csw"])
        jq = get_value(measure(m, Vm))
        worst, worst_name = 0.0, ""
        refs = Dict{String,Matrix{ComplexF64}}()
        for ch in standard_local_meson_channels()
            ref = FR.meson_correlator(S, src, ch.sink_matrix, ch.source_matrix; momenta=moms, coefficient=ch.coefficient)
            refs[String(ch.name)] = ref
            dd = relerr(jq[ch.name], ref)
            dd > worst && (worst = dd; worst_name = String(ch.name))
        end
        record("$tag: 16 channels × 2 momenta = reference", worst <= 1e-9,
            @sprintf("worst %s %.1e; residuals JuliaQCD %.0e, reference %.0e; source %s; %.0f s",
                worst_name, worst, solver_residual(m), res, src, time() - t0);
            worst=worst, worst_channel=worst_name, tolerance=1e-9)

        # 5. measure_mesons.jl
        if stout
            unitary = any(startswith("unitary point:"), split(mout, '\n'))
            got = isfile(joinpath(mdir, "mesons.csv")) ? read_mesons(mdir, traj, L[4]) : Dict{String,Vector{ComplexF64}}()
            if isempty(got)
                record("$tag: measure_mesons.jl = reference", false,
                    "no output; last lines: " * join(last(split(strip(mout), '\n'), 3), " | "))
            else
                w = maximum(relerr(got[ch], refs[ch][:, 1]) for ch in keys(got))
                record("$tag: measure_mesons.jl = reference", w <= 1e-9,
                    @sprintf("%d channels, worst relative difference %.1e", length(got), w);
                    worst=w, tolerance=1e-9, channels=collect(keys(got)))
            end
            warn = filter(l -> occursin("WARN", l), split(mout, '\n'))
            record("$tag: measure_mesons.jl says unitary point", unitary,
                unitary ? "printed \"unitary point\"" :
                isempty(warn) ? "no \"unitary point\" line" : String(first(warn)[1:min(end, 100)]);
                unitary=unitary)
        end
    end

    ok = all(r -> r[2], RESULTS)
    println(@sprintf("%s (%.0f s)", ok ? "ALL PASS" : "SOME CHECKS FAILED", time() - t_start))
    return ok
end

exit(run_with_report(main, ARGS, "check_dynamical") ? 0 : 1)
