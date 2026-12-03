# Measurements on SU(3) 4x4x4x8 configurations saved with saveU:
# the plaquette, the Polyakov loop, the clover energy density, and the
# clover topological charge. One line per file on standard output.
#
#   julia legacy_measure.jl conf_a.jld2 conf_b.jld2 ...
#
using Gaugefields
using Wilsonloop
using LinearAlgebra

const NX = 4
const NY = 4
const NZ = 4
const NT = 8
const NC = 3
const Dim = 4

function make_cloverloops(μ, ν; Dim=4)
    loops = Wilsonline{Dim}[]
    loop_righttop = Wilsonline([(μ, 1), (ν, 1), (μ, -1), (ν, -1)])
    loop_lefttop = Wilsonline([(ν, 1), (μ, -1), (ν, -1), (μ, 1)])
    loop_rightbottom = Wilsonline([(ν, -1), (μ, 1), (ν, 1), (μ, -1)])
    loop_leftbottom = Wilsonline([(μ, -1), (ν, -1), (μ, 1), (ν, 1)])
    push!(loops, loop_righttop)
    push!(loops, loop_lefttop)
    push!(loops, loop_rightbottom)
    push!(loops, loop_leftbottom)
    return loops
end

function cloverloops(Dim)
    loops_μν = Matrix{Vector{Wilsonline{Dim}}}(undef, Dim, Dim)
    for μ = 1:Dim
        for ν = 1:Dim
            loops_μν[μ, ν] = Wilsonline{Dim}[]
            if ν == μ
                continue
            end
            loops_μν[μ, ν] = make_cloverloops(μ, ν, Dim=Dim)
        end
    end
    return loops_μν
end

# UμνTA[μ,ν] = traceless anti-Hermitian part of the sum of the four clover leaves
function calc_UμνTA!(UμνTA, loops_μν, U, temps)
    for μ = 1:Dim
        for ν = 1:Dim
            if ν == μ
                continue
            end
            evaluate_gaugelinks!(temps[1], loops_μν[μ, ν], U, temps[2:3])
            Traceless_antihermitian!(UμνTA[μ, ν], temps[1])
        end
    end
    return
end

function epsilon_tensor(μ, ν, ρ, σ)
    p = [μ, ν, ρ, σ]
    length(unique(p)) == 4 || return 0
    s = 1
    for i = 1:4
        for j = i+1:4
            if p[i] > p[j]
                s = -s
            end
        end
    end
    return s
end

# E = -(1/V) sum_x sum_{μ<ν} tr F_μν^2 with F_μν = UμνTA[μ,ν]/4
function calculate_energy_density(UμνTA, U)
    NV = U[1].NV
    E = 0.0 + 0.0im
    for μ = 1:Dim
        for ν = 1:Dim
            if μ == ν
                continue
            end
            E += -tr(UμνTA[μ, ν], UμνTA[μ, ν]) / 2
        end
    end
    return real(E) / (NV * 4^2)
end

# Q = -1/(32π²) sum_x ε_μνρσ tr F_μν F_ρσ with F_μν = UμνTA[μ,ν]/4
function calc_Q(UμνTA, numofloops, U)
    Q = 0.0
    for μ = 1:Dim
        for ν = 1:Dim
            if ν == μ
                continue
            end
            for ρ = 1:Dim
                for σ = 1:Dim
                    if ρ == σ
                        continue
                    end
                    s = tr(UμνTA[μ, ν], UμνTA[ρ, σ])
                    Q += epsilon_tensor(μ, ν, ρ, σ) * s / numofloops^2
                end
            end
        end
    end
    return -real(Q) / (32 * (π^2))
end

function main(filenames)
    println("# file plaquette polyakov_re polyakov_im energy_density topological_charge")
    for filename in filenames
        U = loadU(filename)
        @assert size(U[1]) == (NC, NC, NX, NY, NZ, NT)
        temp1 = similar(U[1])
        temp2 = similar(U[1])
        temp3 = similar(U[1])
        UμνTA = Matrix{typeof(U[1])}(undef, Dim, Dim)
        for μ = 1:Dim
            for ν = 1:Dim
                UμνTA[μ, ν] = similar(U[1])
            end
        end
        loops_μν = cloverloops(Dim)

        comb = 6 # number of planes
        factor = 1 / (comb * U[1].NV * U[1].NC)

        plaq = calculate_Plaquette(U, temp1, temp2) * factor
        poly = calculate_Polyakov_loop(U, temp1, temp2) / NC
        calc_UμνTA!(UμνTA, loops_μν, U, [temp1, temp2, temp3])
        E = calculate_energy_density(UμνTA, U)
        Q = calc_Q(UμνTA, 4, U)
        println("$filename $plaq $(real(poly)) $(imag(poly)) $E $Q")
    end
end

main(ARGS)
