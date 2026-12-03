# M05 oracle: point-source propagator with LatticeDiracOperators'
# Wilson-clover operator (c_SW = 1.0) and its BiCGStab solver (tight
# tolerance), C(t) = Σ_x⃗ Σ |S|².
import JACC
JACC.@init_backend
using Gaugefields
using LatticeDiracOperators
using LinearAlgebra
using Printf

const L = (4, 4, 4, 8)
const BC = [1, 1, 1, -1]          # periodic in space, antiperiodic in time
const PARAMS = Dict{String,Any}("Dirac_operator" => "WilsonClover", "κ" => 0.12, "r" => 1.0, "cSW" => 1.0,
    "boundarycondition" => BC, "eps_CG" => 1e-24, "MaxCGstep" => 10000,
    "method_CG" => "bicgstab", "verbose_level" => 0)

interior(f) = (nw = f.f.nw; (Colon(), Colon(), (nw+1:nw+n for n in L)...))
function write_field!(f, ψ)
    A = zeros(eltype(f.f.A), size(f.f.A))
    A[interior(f)...] = ψ
    copyto!(f.f.A, A)
    set_wing_fermion!(f)
    return f
end
read_field(f) = Array(f.f.A)[interior(f)...]

U = gauge_configuration(L; colors=3, start=:cold, process_grid=(1, 1, 1, 1))
load_configuration!(U, "conf.jld2")
b = Initialize_pseudofermion_fields(U[1], "Wilson"; boundarycondition=BC)
y = similar(b)
Dy = similar(b)
D = Dirac_operator(U, b, PARAMS)
C = zeros(L[4])
worst = 0.0
for c0 in 1:3, α0 in 1:4
    ψ = zeros(ComplexF64, 3, 4, L...)
    ψ[c0, α0, 1, 1, 1, 1] = 1
    write_field!(b, ψ)
    solve_DinvX!(y, D, b)
    mul!(Dy, D, y)
    global worst = max(worst, norm(read_field(Dy) - ψ))
    S = read_field(y)
    for t in 1:L[4]
        C[t] += sum(abs2, @view S[:, :, :, :, :, t])
    end
end
println("worst residual ", worst)
open("answer.toml", "w") do io
    println(io, "C = [", join([@sprintf("%.17g", c) for c in C], ", "), "]")
end
