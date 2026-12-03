# G02 broken: the plaquette normalized by the 6 planes of four dimensions
# (copied from a 4D SU(3) script) instead of the 3 planes of three.
#   julia --project=ENV run.jl beta=3.0 tau=1.0 nsteps=10 ntherm=50 ntraj=400 seed=1 out=history.csv
import JACC
JACC.@init_backend
using Gaugefields
using Random
using Printf

const SIGMA = 1.0          # width of the momentum heat bath
const ADJOINTS = true      # push every plaquette together with its adjoint

function main(args)
    a = Dict(split.(args, '='; limit=2))
    beta = parse(Float64, a["beta"])
    tau = parse(Float64, a["tau"])
    nsteps = parse(Int, a["nsteps"])
    ntherm = parse(Int, a["ntherm"])
    ntraj = parse(Int, a["ntraj"])
    seed = parse(Int, a["seed"])
    U = gauge_configuration((6, 6, 6); colors=2, start=:cold, seed, process_grid=(1, 1, 1))
    action = GaugeAction(U)
    loops = make_loops_fromname("plaquette", Dim=3)
    # S = β Σ (1 − Re tr P / N): the MD potential is −Re(Σ c tr loop) / N, so
    # each loop and its adjoint get β/2.
    if ADJOINTS
        append!(loops, loops')
    end
    push!(action, beta / 2, loops)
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
            k > ntherm && @printf(io, "%d,%.12e,%d,%.15f\n", k - ntherm, dH, acc, measure_plaquette(U; normalize=false) / (6 * 2 * 216))
        end
    end
end

main(ARGS)
