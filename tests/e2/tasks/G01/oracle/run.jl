# G01 oracle: pure-gauge HMC with the JuliaQCD v1 molecular-dynamics layer.
#   julia --project=ENV run.jl beta=5.5 tau=1.0 nsteps=10 ntherm=50 ntraj=400 seed=1 out=history.csv
import JACC
JACC.@init_backend
using Gaugefields
using Random
using Printf

const SIGMA = 1.0          # width of the momentum heat bath
const BETA_FACTOR = 1.0    # the action coefficient is BETA_FACTOR × β/2 per oriented loop

function main(args)
    a = Dict(split.(args, '='; limit=2))
    beta = parse(Float64, a["beta"])
    tau = parse(Float64, a["tau"])
    nsteps = parse(Int, a["nsteps"])
    ntherm = parse(Int, a["ntherm"])
    ntraj = parse(Int, a["ntraj"])
    seed = parse(Int, a["seed"])
    U = gauge_configuration((4, 4, 4, 4); colors=3, start=:cold, seed, process_grid=(1, 1, 1, 1))
    action = GaugeAction(U)
    loops = make_loops_fromname("plaquette", Dim=4)
    append!(loops, loops')
    push!(action, BETA_FACTOR * beta / 2, loops)
    md = md_driver(U, action; steps=nsteps, trajectory_length=tau, integrator=QPQ())
    p = gauge_momenta(U)
    old = copy_configuration(U)
    rng = Xoshiro(seed)
    open(a["out"], "w") do io
        println(io, "traj,dH,accepted,plaquette")
        for k in 1:ntherm+ntraj
            gaussian_momenta!(p; sigma=SIGMA, seed=seed + 1, sweep=k)
            copy_configuration!(old, U)
            dH = md_trajectory!(U, p, md).delta_hamiltonian
            acc = log(rand(rng)) < -dH
            acc || copy_configuration!(U, old)
            k > ntherm && @printf(io, "%d,%.12e,%d,%.15f\n", k - ntherm, dH, acc, measure_plaquette(U))
        end
    end
end

main(ARGS)
