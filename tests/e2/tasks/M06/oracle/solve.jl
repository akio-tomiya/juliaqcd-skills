# M06 oracle: the matrix of LatticeDiracOperators' Wilson operator, built
# column by column with mul!, and Arpack in shift-invert mode (sigma = 0),
# which finds the eigenvalues nearest 0, i.e. those of smallest |λ|.
import JACC
JACC.@init_backend
using Gaugefields
using LatticeDiracOperators
using QCDMeasurements
using LinearAlgebra
using SparseArrays
using Printf

const L = (4, 4, 4, 4)
const BC = [1, 1, 1, -1]          # periodic in space, antiperiodic in time
const KAPPA = 0.15

interior(f) = (nw = f.f.nw; (Colon(), Colon(), (nw+1:nw+n for n in L)...))
function write_field!(f, ψ)
    A = zeros(eltype(f.f.A), size(f.f.A))
    A[interior(f)...] = ψ
    copyto!(f.f.A, A)
    set_wing_fermion!(f)
    return f
end
read_field(f) = Array(f.f.A)[interior(f)...]

"Sparse matrix of D (column j = D e_j, in the order of ψ[c, α, x, y, z, t])."
function dirac_matrix(U, bc)
    x = Initialize_pseudofermion_fields(U[1], "Wilson"; boundarycondition=bc)
    y = similar(x)
    D = Dirac_operator(U, x, Dict{String,Any}("Dirac_operator" => "Wilson", "κ" => KAPPA, "r" => 1.0,
        "boundarycondition" => bc, "verbose_level" => 0))
    sz = size(read_field(x))
    rows, cols, vals = Int[], Int[], ComplexF64[]
    e = zeros(ComplexF64, sz)
    for j in 1:prod(sz)
        e[j] = 1
        write_field!(x, e)
        mul!(y, D, x)
        col = read_field(y)
        e[j] = 0
        for i in findall(!iszero, col)
            push!(rows, LinearIndices(col)[i]); push!(cols, j); push!(vals, col[i])
        end
    end
    return sparse(rows, cols, vals, prod(sz), prod(sz))
end

U = gauge_configuration(L; colors=3, start=:cold, process_grid=(1, 1, 1, 1))
load_configuration!(U, "conf.jld2")
M = dirac_matrix(U, BC)
λ = QCDMeasurements.Arpack.eigs(M; nev=10, sigma=0.0, tol=1e-14)[1]
λ = λ[sortperm(abs.(λ))][1:6]
println(λ)
open("answer.toml", "w") do io
    println(io, "re = [", join([@sprintf("%.17g", real(z)) for z in λ], ", "), "]")
    println(io, "im = [", join([@sprintf("%.17g", imag(z)) for z in λ], ", "), "]")
end
