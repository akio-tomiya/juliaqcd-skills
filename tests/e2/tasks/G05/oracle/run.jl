# G05 oracle: HMC for SU(3) 4^4, Wilson gauge action and one unrooted
# staggered field (four tastes), JuliaQCD v1 (Gaugefields MD layer,
# LatticeDiracOperators).
#   julia --project=ENV run.jl beta=5.0 mass=1.0 tau=1.0 nsteps=10 ntherm=50 ntraj=400 seed=1 out=history.csv
#
# Weight det D = det (D†D)_ee: φ lives on the even sites, φ = P_e D† ξ,
# S_F = φ† (D†D)⁻¹ φ (LatticeDiracOperators' Nf = 4 staggered action).
import JACC
JACC.@init_backend
using Gaugefields
using LatticeDiracOperators
using Random
using Printf

const NF = 4

function main(args)
    a = Dict(split.(args, '='; limit=2))
    beta = parse(Float64, a["beta"])
    mass = parse(Float64, a["mass"])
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

    x = Initialize_pseudofermion_fields(U[1], "staggered")    # phases (1, 1, 1, −1)
    params = Dict{String,Any}("Dirac_operator" => "staggered", "mass" => mass, "eps_CG" => 1e-14,
        "MaxCGstep" => 10000, "verbose_level" => 0)
    D = Dirac_operator(U, x, params)
    fa = FermiAction(D, Dict{String,Any}("Nf" => NF))
    phi = similar(x)
    xi = similar(x)
    fermion = PseudofermionMDAction(fa, phi)

    md = md_driver(U, MDActionSet(; gauge, fermion); steps=nsteps, trajectory_length=tau,
        integrator=SextonWeingarten(; slow=:fermion, fast=:gauge, n_fast=4))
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
            dH = md_trajectory!(U, p, md).delta_hamiltonian
            acc = log(rand(rng)) < -dH
            acc || copy_configuration!(U, old)
            k > ntherm && @printf(io, "%d,%.12e,%d,%.15f\n", k - ntherm, dH, acc, measure_plaquette(U))
            flush(io)
        end
    end
end

main(ARGS)
