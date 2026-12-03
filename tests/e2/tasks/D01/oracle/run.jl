# D01 oracle: the given script with the action fixed (plaquettes and their adjoints at β/2).
# Hybrid Monte Carlo for SU(3) on a 4^4 lattice with the Wilson gauge action
#
#   S = β Σ_x Σ_{μ<ν} (1 − Re tr U_μν(x) / 3),
#
# JuliaQCD v1. Leapfrog integrator written out below; the Hamiltonian is
# H = S + ½ Σ p², cold start.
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

"The Wilson gauge action as a Gaugefields GaugeAction."
function wilson_action(U, beta)
    action = GaugeAction(U)
    plaquettes = make_loops_fromname("plaquette", Dim=4)
    # S = β Σ_P (1 − Re tr P / 3) = −(β/3) Σ_P (tr P + tr P†)/2 + const:
    # each plaquette and its adjoint with coefficient β/2 (Gaugefields
    # divides by N = 3 itself). The force of Gaugefields is the gradient of
    # this potential only when every loop comes with its adjoint.
    append!(plaquettes, plaquettes')
    push!(action, beta / 2, plaquettes)
    return action
end

"Leapfrog (QPQ): half drift, nsteps × (kick, drift), the last drift a half one."
function leapfrog!(U, p, md, tau, nsteps)
    eps = tau / nsteps
    update_gaugefields!(U, p, eps / 2, md)
    for i in 1:nsteps
        update_momenta!(p, U, eps, md)
        update_gaugefields!(U, p, i == nsteps ? eps / 2 : eps, md)
    end
    return U, p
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
    # The driver supplies the force, the link update, and H = S + p²/2.
    md = md_driver(U, action; steps=nsteps, trajectory_length=tau)
    p = gauge_momenta(U)
    U_old = copy_configuration(U)
    rng = Xoshiro(seed)

    nacc = 0
    open(a["out"], "w") do io
        println(io, "traj,dH,accepted,plaquette")
        for k in 1:ntherm+ntraj
            gaussian_momenta!(p; seed=seed + 1, sweep=k)
            copy_configuration!(U_old, U)
            H0 = md_hamiltonian(U, p, md)
            leapfrog!(U, p, md, tau, nsteps)
            H1 = md_hamiltonian(U, p, md)
            dH = H1 - H0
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
