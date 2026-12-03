# M07 oracle: the matrix of LatticeDiracOperators' staggered operator, built
# column by column with mul!, and the trace of its dense inverse.
import JACC
JACC.@init_backend
using Gaugefields
using LatticeDiracOperators
using LinearAlgebra
using Printf

const L = (4, 4, 4, 4)
const BC = [1, 1, 1, -1]          # periodic in space, antiperiodic in time
const MASS = 0.05

interior(f) = (nw = f.f.nw; (Colon(), Colon(), (nw+1:nw+n for n in L)...))
function write_field!(f, χ)
    A = zeros(eltype(f.f.A), size(f.f.A))
    A[interior(f)...] = χ
    copyto!(f.f.A, A)
    set_wing_fermion!(f)
    return f
end
read_field(f) = Array(f.f.A)[interior(f)...]

U = gauge_configuration(L; colors=3, start=:cold, process_grid=(1, 1, 1, 1))
load_configuration!(U, "conf.jld2")
x = Initialize_pseudofermion_fields(U[1], "staggered"; boundarycondition=BC)
y = similar(x)
D = Dirac_operator(U, x, Dict{String,Any}("Dirac_operator" => "staggered", "mass" => MASS,
    "boundarycondition" => BC, "verbose_level" => 0))
sz = size(read_field(x))
N = prod(sz)
M = zeros(ComplexF64, N, N)
e = zeros(ComplexF64, sz)
for j in 1:N
    e[j] = 1
    write_field!(x, e)
    mul!(y, D, x)
    M[:, j] = vec(read_field(y))
    e[j] = 0
end
Σ = tr(inv(M)) / prod(L)
println("Σ = ", Σ)
open("answer.toml", "w") do io
    @printf(io, "condensate = %.17g\n", real(Σ))
end
