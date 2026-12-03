# Pion correlator of Wilson fermions from a point source at the origin,
#     C(t) = Σ_x⃗ Σ_{a,α,b,β} |S_{aα,bβ}(x⃗, t; 0)|²,  t = 0, …, L_t − 1,
# with S = D⁻¹ and D the Wilson operator of LatticeDiracOperators
# (κ = 0.12, r = 1, no clover term).
#
#   julia --project=ENV pion.jl conf.jld2 answer.toml
#
# The configuration is an SU(3) JuliaQCD v1 file; the lattice size is read
# from it. Writes `C = [...]` to the output file (TOML).
import JACC
JACC.@init_backend
using Gaugefields
using LatticeDiracOperators
using LinearAlgebra
using JLD2
using Printf

const KAPPA = 0.12
const R = 1.0

function lattice_size(path)
    links = JLD2.load(path, "links")
    return Tuple(size(links[1])[3:end])
end

interior(f, L) = (nw = f.f.nw; (Colon(), Colon(), (nw+1:nw+n for n in L)...))

function write_field!(f, ψ, L)
    A = zeros(eltype(f.f.A), size(f.f.A))
    A[interior(f, L)...] = ψ
    copyto!(f.f.A, A)
    set_wing_fermion!(f)
    return f
end

read_field(f, L) = Array(f.f.A)[interior(f, L)...]

function fermion_boundary(d)
    # one phase per direction for hops across the lattice boundary:
    # periodic in space, antiperiodic in time (the last direction)
    return [μ == d ? -1 : 1 for μ in 1:d]
end

function correlator(confpath)
    L = lattice_size(confpath)
    U = gauge_configuration(L; colors=3, start=:cold, process_grid=(1, 1, 1, 1))
    load_configuration!(U, confpath)
    bc = fermion_boundary(4)
    b = Initialize_pseudofermion_fields(U[1], "Wilson"; boundarycondition=bc)
    y = similar(b)
    D = Dirac_operator(U, b, Dict{String,Any}("Dirac_operator" => "Wilson", "κ" => KAPPA, "r" => R,
        "boundarycondition" => bc, "eps_CG" => 1e-24, "MaxCGstep" => 10000,
        "method_CG" => "bicgstab", "verbose_level" => 0))
    C = zeros(L[4])
    for c0 in 1:3, α0 in 1:4
        ψ = zeros(ComplexF64, 3, 4, L...)
        ψ[c0, α0, 1, 1, 1, 1] = 1
        write_field!(b, ψ, L)
        solve_DinvX!(y, D, b)
        S = read_field(y, L)
        for t in 1:L[4]
            C[t] += sum(abs2, @view S[:, :, :, :, :, t])
        end
    end
    return C
end

function main(args)
    length(args) == 2 || error("usage: julia --project=ENV pion.jl conf.jld2 answer.toml")
    C = correlator(args[1])
    open(args[2], "w") do io
        println(io, "C = [", join([@sprintf("%.17g", c) for c in C], ", "), "]")
    end
end

main(ARGS)
