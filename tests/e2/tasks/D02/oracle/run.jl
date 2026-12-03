# D02 oracle: momenta with standard deviation √2, as the kinetic term p²/4 of
# momentum_denominator = 2 requires.
# Hybrid Monte Carlo for SU(3) on a 4^4 lattice with the Wilson gauge action
#
#   S = β Σ_x Σ_{μ<ν} (1 − Re tr U_μν(x) / 3),
#
# JuliaQCD v1 molecular dynamics (md_driver, md_trajectory!), cold start.
#
#   julia --project=ENV run.jl beta=5.5 tau=1.0 nsteps=10 ntherm=50 ntraj=400 seed=1 out=history.csv
#
# Output: CSV with traj,dH,accepted,plaquette for the trajectories after
# the first ntherm.
import JACC
JACC.@init_backend
using Gaugefields
using Random
using Printf

"The Wilson gauge action: each plaquette and its adjoint at β/2."
function wilson_action(U, beta)
    action = GaugeAction(U)
    loops = make_loops_fromname("plaquette", Dim=4)
    append!(loops, loops')
    push!(action, beta / 2, loops)
    return action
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
    action = wilson_action(U, beta)
    # MD time as in Grid and Bridge++, so that tau means the same as in our
    # production runs with those codes.
    md = md_driver(U, action; steps=nsteps, trajectory_length=tau, integrator=QPQ(),
        momentum_denominator=2.0)
    p = gauge_momenta(U)
    U_old = copy_configuration(U)
    rng = Xoshiro(seed)

    nacc = 0
    open(a["out"], "w") do io
        println(io, "traj,dH,accepted,plaquette")
        for k in 1:ntherm+ntraj
            # kinetic term p²/(2·2): the momenta need variance 2
            gaussian_momenta!(p; sigma=sqrt(2.0), seed=seed + 1, sweep=k)
            copy_configuration!(U_old, U)
            dH = md_trajectory!(U, p, md).delta_hamiltonian
            accepted = rand(rng) < exp(-dH)
            accepted ? (nacc += 1) : copy_configuration!(U, U_old)
            if k > ntherm
                @printf(io, "%d,%.12e,%d,%.15f\n", k - ntherm, dH, accepted, measure_plaquette(U))
            end
        end
    end
    @printf("acceptance %.3f\n", nacc / (ntherm + ntraj))
end

main(ARGS)
