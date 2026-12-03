# Reference <P> (and <R> for c1 ≠ 0) by E2Ref's single-link Metropolis, for
# the generation tasks. Run once per parameter set, several independent
# chains in parallel processes, and combine with combine= (below).
#
#   julia metropolis_reference.jl colors=3 lattice=4,4,4,4 beta=5.5 [c1=0] \
#       sweeps=3000 therm=300 seed=1 out=chain_1.csv
#   julia metropolis_reference.jl combine=chain_1.csv,chain_2.csv,... [bins=20] > reference.toml
#
# Each chain starts cold, discards `therm` sweeps, and writes one line per
# sweep (plaquette, rectangle). The combined error is from bins of each
# chain (bins per chain), pooled over chains.
include(joinpath(@__DIR__, "E2Ref.jl"))
using .E2Ref
using Random
using Printf

a = Dict(split.(ARGS, '='; limit=2))
function combine(files, nb)
    bp = Float64[]
    br = Float64[]
    nsweeps = 0
    header = ""
    for f in files
        lines = readlines(f)
        header = lines[1]
        rows = [parse.(Float64, split(l, ',')) for l in lines[3:end]]
        nsweeps += length(rows)
        n = length(rows) ÷ nb
        for i in 1:nb
            blk = rows[(i-1)*n+1:i*n]
            push!(bp, sum(r[1] for r in blk) / n)
            push!(br, sum(r[2] for r in blk) / n)
        end
    end
    m(x) = sum(x) / length(x)
    e(x) = sqrt(sum(abs2, x .- m(x)) / (length(x) * (length(x) - 1)))
    println("# ", header)
    println("# chains = ", length(files), ", measured sweeps = ", nsweeps, ", bins = ", length(bp))
    @printf("plaquette = %.10f\nplaquette_error = %.10f\nrectangle = %.10f\nrectangle_error = %.10f\n",
        m(bp), e(bp), m(br), e(br))
end

if haskey(a, "combine")
    combine(split(a["combine"], ','), parse(Int, get(a, "bins", "20")))
    exit(0)
end

colors = parse(Int, a["colors"])
L = Tuple(parse.(Int, split(a["lattice"], ',')))
beta = parse(Float64, a["beta"])
c1 = parse(Float64, get(a, "c1", "0"))
sweeps = parse(Int, a["sweeps"])
therm = parse(Int, a["therm"])
rng = Xoshiro(parse(Int, a["seed"]))
U = E2Ref.cold_field(L, colors)
open(a["out"], "w") do io
    println(io, "colors=$colors lattice=$(join(L, 'x')) beta=$beta c1=$c1 sweeps=$sweeps therm=$therm seed=$(a["seed"])")
    println(io, "plaquette,rectangle")
    t0 = time()
    for k in 1:therm+sweeps
        acc = E2Ref.metropolis_sweep!(U, beta, rng; c1)
        if k > therm
            @printf(io, "%.15f,%.15f\n", E2Ref.plaquette(U), c1 == 0 && any(<(3), L) ? NaN : E2Ref.rectangle(U))
            flush(io)
        elseif k == 10
            @printf(stderr, "10 sweeps in %.1f s, acceptance %.2f\n", time() - t0, acc)
        end
    end
end
