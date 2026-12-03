# Pure-gauge HMC for SU(3) on a 4^4 lattice with the Wilson gauge action
#
#   S = β Σ_x Σ_{μ<ν} (1 − Re tr U_μν(x) / 3),
#
# written for Gaugefields before v1. Cold start, leapfrog (QPQ) integrator
# with MDsteps steps over a unit trajectory, Metropolis accept/reject.
# Prints one line per trajectory: trajectory, ΔH, accepted, plaquette.
#
#   julia legacy_hmc.jl
#
using Gaugefields
using LinearAlgebra
using Random

const NX = 4
const NY = 4
const NZ = 4
const NT = 4
const Nwing = 1
const Dim = 4
const NC = 3

const β = 5.5
const MDsteps = 10
const Δτ = 1 / MDsteps
const ntherm = 50
const ntraj = 400

function calc_action(gauge_action, U, p)
    NC = U[1].NC
    Sg = -evaluate_GaugeAction(gauge_action, U) / NC
    Sp = p * p / 2
    return real(Sg + Sp)
end

function U_update!(U, p, ϵ, Δτ, Dim, gauge_action)
    temps = get_temporary_gaugefields(gauge_action)
    temp1 = temps[1]
    temp2 = temps[2]
    expU = temps[3]
    W = temps[4]
    for μ = 1:Dim
        exptU!(expU, ϵ * Δτ, p[μ], [temp1, temp2])
        mul!(W, expU, U[μ])
        substitute_U!(U[μ], W)
    end
end

# p -> p - ϵΔτ/NC TA(U dS/dU)
function P_update!(U, p, ϵ, Δτ, Dim, gauge_action)
    NC = U[1].NC
    temps = get_temporary_gaugefields(gauge_action)
    dSdUμ = temps[end]
    factor = -ϵ * Δτ / NC
    for μ = 1:Dim
        calc_dSdUμ!(dSdUμ, gauge_action, μ, U)
        mul!(temps[1], U[μ], dSdUμ)
        Traceless_antihermitian_add!(p[μ], factor, temps[1])
    end
end

function MDstep!(gauge_action, U, p, MDsteps, Dim, Uold)
    gauss_distribution!(p)
    Hold = calc_action(gauge_action, U, p)
    substitute_U!(Uold, U)
    for istep = 1:MDsteps
        U_update!(U, p, 0.5, Δτ, Dim, gauge_action)
        P_update!(U, p, 1.0, Δτ, Dim, gauge_action)
        U_update!(U, p, 0.5, Δτ, Dim, gauge_action)
    end
    Hnew = calc_action(gauge_action, U, p)
    dH = Hnew - Hold
    accepted = rand() <= exp(-dH)
    accepted || substitute_U!(U, Uold)
    return dH, accepted
end

function main()
    Random.seed!(123)
    U = Initialize_Gaugefields(NC, Nwing, NX, NY, NZ, NT, condition="cold", randomnumber="Reproducible")

    gauge_action = GaugeAction(U)
    plaqloop = make_loops_fromname("plaquette")
    append!(plaqloop, plaqloop')
    push!(gauge_action, β / 2, plaqloop)

    p = initialize_TA_Gaugefields(U)
    Uold = similar(U)
    temp1 = similar(U[1])
    temp2 = similar(U[1])
    comb = 6
    factor = 1 / (comb * U[1].NV * U[1].NC)

    numaccepted = 0
    for itrj = 1:ntherm+ntraj
        dH, accepted = MDstep!(gauge_action, U, p, MDsteps, Dim, Uold)
        numaccepted += accepted
        plaq = calculate_Plaquette(U, temp1, temp2) * factor
        itrj > ntherm && println("$(itrj - ntherm) $dH $(Int(accepted)) $plaq")
    end
    println("# acceptance $(numaccepted / (ntherm + ntraj))")
end

main()
