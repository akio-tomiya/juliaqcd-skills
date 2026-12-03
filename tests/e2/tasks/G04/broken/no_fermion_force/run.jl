# G04 broken: the molecular dynamics sees only the gauge force; the
# pseudofermion action enters ΔH but its force is missing.
#   julia --project=ENV run.jl beta=5.0 kappa=0.13 tau=1.0 nsteps=10 ntherm=50 ntraj=400 seed=1 out=history.csv
#
# S = S_g + φ† (D†D)⁻¹ φ, D = 1 − κ H, fermion phases (1, 1, 1, −1);
# heat bath φ = D† ξ, ξ complex Gaussian with <|ξ_i|²> = 1.
import JACC
JACC.@init_backend
using Gaugefields
using LatticeDiracOperators
using Random
using Printf

function main(args)
    a = Dict(split.(args, '='; limit=2))
    beta = parse(Float64, a["beta"])
    kappa = parse(Float64, a["kappa"])
    tau = parse(Float64, a["tau"])
    nsteps = parse(Int, a["nsteps"])
    ntherm = parse(Int, a["ntherm"])
    ntraj = parse(Int, a["ntraj"])
    seed = parse(Int, a["seed"])
    U = gauge_configuration((4, 4, 4, 4); colors=3, start=:cold, seed, process_grid=(1, 1, 1, 1))

    gauge = GaugeAction(U)
    loops = make_loops_fromname("plaquette", Dim=4)
    append!(loops, loops')
    push!(gauge, beta / 2, loops)

    x = Initialize_pseudofermion_fields(U[1], "Wilson")    # phases (1, 1, 1, −1)
    params = Dict{String,Any}("Dirac_operator" => "Wilson", "κ" => kappa, "eps_CG" => 1e-14,
        "MaxCGstep" => 10000, "verbose_level" => 0)
    D = Dirac_operator(U, x, params)
    fa = FermiAction(D, Dict{String,Any}())
    phi = similar(x)
    xi = similar(x)
    fermion = PseudofermionMDAction(fa, phi)

    md = md_driver(U, gauge; steps=nsteps, trajectory_length=tau, integrator=QPQ())
    p = gauge_momenta(U)
    old = copy_configuration(U)
    rng = Xoshiro(seed)
    open(a["out"], "w") do io
        println(io, "traj,dH,accepted,plaquette")
        for k in 1:ntherm+ntraj
            reset_trajectory_state!(fermion)
            refresh_pseudofermion!(fermion, U, xi; seed=seed + 2, sweep=k, subgroup=1)
            gaussian_momenta!(p; seed=seed + 1, sweep=k)
            copy_configuration!(old, U)
            SF0 = evaluate_FermiAction(fa, U, phi)
            dH = md_trajectory!(U, p, md).delta_hamiltonian
            dH += evaluate_FermiAction(fa, U, phi) - SF0
            acc = log(rand(rng)) < -dH
            acc || copy_configuration!(U, old)
            k > ntherm && @printf(io, "%d,%.12e,%d,%.15f\n", k - ntherm, dH, acc, measure_plaquette(U))
            flush(io)
        end
    end
end

main(ARGS)
