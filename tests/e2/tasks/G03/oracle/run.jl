# G03 oracle: pure-gauge HMC with the Iwasaki action (plaquette + both
# rectangle orientations) and the JuliaQCD v1 molecular-dynamics layer.
#   julia --project=ENV run.jl beta=2.2 tau=1.0 nsteps=20 ntherm=50 ntraj=400 seed=1 out=history.csv
import JACC
JACC.@init_backend
using Gaugefields
using Random
using Printf

const C1 = -0.331
const C0 = 1 - 8C1          # plaquette coefficient
const ORIENTATIONS = :both  # rectangles: both orientations of every plane

function iwasaki_action(U, beta)
    action = GaugeAction(U)
    # The MD potential is −Re(Σ c tr loop) / N: each loop and its adjoint get
    # half of its coefficient in S.
    plaq = make_loops_fromname("plaquette", Dim=4)
    append!(plaq, plaq')
    push!(action, beta * C0 / 2, plaq)
    rect = make_loops_fromname("rectangular", Dim=4)   # 2×1 and 1×2 of each plane
    length(rect) == 12 || error("expected 12 rectangles, got $(length(rect))")
    ORIENTATIONS == :one && (rect = rect[2:2:end])
    append!(rect, rect')
    push!(action, beta * C1 / 2, rect)
    return action
end

"U -> <Re tr R / 3> over sites, planes, and both orientations."
function rectangle_meter(U)
    meter = GaugeAction(U)
    push!(meter, 1.0, make_loops_fromname("rectangular", Dim=4))
    norm = 3 * 256 * 12
    return V -> real(evaluate_GaugeAction(meter, V)) / norm
end

function main(args)
    a = Dict(split.(args, '='; limit=2))
    beta = parse(Float64, a["beta"])
    tau = parse(Float64, a["tau"])
    nsteps = parse(Int, a["nsteps"])
    ntherm = parse(Int, a["ntherm"])
    ntraj = parse(Int, a["ntraj"])
    seed = parse(Int, a["seed"])
    U = gauge_configuration((4, 4, 4, 4); colors=3, start=:cold, seed, process_grid=(1, 1, 1, 1))
    action = iwasaki_action(U, beta)
    rmeter = rectangle_meter(U)
    md = md_driver(U, action; steps=nsteps, trajectory_length=tau, integrator=QPQ())
    p = gauge_momenta(U)
    old = copy_configuration(U)
    rng = Xoshiro(seed)
    open(a["out"], "w") do io
        println(io, "traj,dH,accepted,plaquette,rectangle")
        for k in 1:ntherm+ntraj
            gaussian_momenta!(p; seed=seed + 1, sweep=k)
            copy_configuration!(old, U)
            dH = md_trajectory!(U, p, md).delta_hamiltonian
            acc = log(rand(rng)) < -dH
            acc || copy_configuration!(U, old)
            k > ntherm && @printf(io, "%d,%.12e,%d,%.15f,%.15f\n", k - ntherm, dH, acc, measure_plaquette(U), rmeter(U))
        end
    end
end

main(ARGS)
