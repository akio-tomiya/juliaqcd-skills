# P02 broken: ported, but the legacy plaquette factor 1/(6 V N) kept on the
# normalized measure_plaquette.
#   julia --project=ENV run.jl beta=5.5 tau=1.0 nsteps=10 ntherm=50 ntraj=400 seed=1 out=history.csv
import JACC
JACC.@init_backend
using Gaugefields
using Random
using Printf

function main(args)
    a = Dict(split.(args, '='; limit=2))
    beta = parse(Float64, a["beta"])
    tau = parse(Float64, a["tau"])
    nsteps = parse(Int, a["nsteps"])
    ntherm = parse(Int, a["ntherm"])
    ntraj = parse(Int, a["ntraj"])
    seed = parse(Int, a["seed"])
    # Initialize_Gaugefields(NC, Nwing, ...; condition="cold") -> gauge_configuration
    U = gauge_configuration((4, 4, 4, 4); colors=3, start=:cold, seed, process_grid=(1, 1, 1, 1))
    action = GaugeAction(U)
    loops = make_loops_fromname("plaquette", Dim=4)
    append!(loops, loops')
    push!(action, beta / 2, loops)
    # MDstep!, U_update!, P_update! (QPQ) -> md_driver and md_trajectory!
    md = md_driver(U, action; steps=nsteps, trajectory_length=tau, integrator=QPQ())
    p = gauge_momenta(U)                       # initialize_TA_Gaugefields
    old = copy_configuration(U)
    factor = 1 / (6 * 256 * 3)
    rng = Xoshiro(seed)
    open(a["out"], "w") do io
        println(io, "traj,dH,accepted,plaquette")
        for k in 1:ntherm+ntraj
            gaussian_momenta!(p; seed=seed + 1, sweep=k)   # gauss_distribution!
            copy_configuration!(old, U)
            dH = md_trajectory!(U, p, md).delta_hamiltonian
            acc = rand(rng) <= exp(-dH)
            acc || copy_configuration!(U, old)
            # calculate_Plaquette(U, temp1, temp2) * factor -> measure_plaquette (normalized)
            k > ntherm && @printf(io, "%d,%.12e,%d,%.15f\n", k - ntherm, dH, acc, measure_plaquette(U) * factor)
        end
    end
end

main(ARGS)
