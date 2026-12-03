# Reference <P> with dynamical fermions for the generation tasks G04 and G05:
# quenched single-link Metropolis configurations (E2Ref, Wilson gauge action)
# reweighted with the exact fermion determinant (E2RefFermion operator, dense
# LU). Standard library only.
#
#   julia ref_reweight.jl lattice=4,4,4,4 beta=5.5 sweeps=4000 therm=300 every=10 \
#       seed=1 wilson=0.10,0.12 staggered=0.3,0.5 [threads=2] out=chain_1.csv
#   julia ref_reweight.jl combine=chain_1.csv,chain_2.csv fermion=wilson param=0.12 nf=2 [bins=20]
#
# chain: SU(3), cold start, `therm` sweeps discarded, then every `every`-th
# sweep one line: sweep, plaquette, Re of the Polyakov loop, and the log
# |det D| for each κ in wilson= (column logdet_w<κ>) and each m in
# staggered= (column logdet_s<m>), of
#   Wilson     D = 1 − κ H (E2RefFermion.wilson_matrix, r = 1, no clover)
#   staggered  D = m + D_st (E2RefFermion.staggered_matrix)
# with fermion boundary phases (1, 1, 1, −1).
#
# combine: weights w = |det D|^(nf/nf_one), nf_one = 1 for wilson (det D is
# real for γ5-hermitian D, det D² = |det D|²) and 4 for staggered (one
# unrooted staggered field = 4 tastes, w = det D_st, real and positive for
# m > 0). Prints the reweighted <P> with its error (jackknife over bins of
# each chain), the quenched <P>, and the effective sample size
# (Σw)²/Σw² as a fraction of the number of measurements.
include(joinpath(@__DIR__, "E2Ref.jl"))
include(joinpath(@__DIR__, "E2RefFermion.jl"))
using .E2Ref, .E2RefFermion
using LinearAlgebra
using Random
using Printf

a = Dict(split.(ARGS, '='; limit=2))
const BC = (1, 1, 1, -1)

function logabsdet_dirac(U, fermion, p)
    D = fermion == "wilson" ? E2RefFermion.wilson_matrix(U; kappa=p, bc=BC) :
        fermion == "staggered" ? E2RefFermion.staggered_matrix(U; mass=p, bc=BC) :
        error("fermion=wilson or staggered")
    return logabsdet(lu(Matrix(D)))[1]
end

column(fermion, p) = "logdet_" * fermion[1:1] * string(Float64(p))

function chain(a)
    L = Tuple(parse.(Int, split(a["lattice"], ',')))
    beta = parse(Float64, a["beta"])
    sweeps = parse(Int, a["sweeps"])
    therm = parse(Int, a["therm"])
    every = parse(Int, a["every"])
    plist(key) = haskey(a, key) ? parse.(Float64, split(a[key], ',')) : Float64[]
    params = [[("wilson", p) for p in plist("wilson")]; [("staggered", p) for p in plist("staggered")]]
    rng = Xoshiro(parse(Int, a["seed"]))
    BLAS.set_num_threads(parse(Int, get(a, "threads", "2")))
    U = E2Ref.cold_field(L, 3)
    open(a["out"], "w") do io
        println(io, "# lattice=$(join(L, 'x')) beta=$beta sweeps=$sweeps therm=$therm every=$every seed=$(a["seed"])")
        println(io, "sweep,plaquette,polyakov_re,", join([column(f, p) for (f, p) in params], ','))
        t0 = time()
        for k in 1:therm+sweeps
            E2Ref.metropolis_sweep!(U, beta, rng)
            k > therm && (k - therm) % every == 0 || continue
            ld = [logabsdet_dirac(U, f, p) for (f, p) in params]
            @printf(io, "%d,%.15f,%.15f,%s\n", k - therm, E2Ref.plaquette(U), real(E2Ref.polyakov(U)),
                join([@sprintf("%.12f", x) for x in ld], ','))
            flush(io)
            k - therm == every && @printf(stderr, "first measurement after %.1f s\n", time() - t0)
        end
    end
end

function combine(a)
    files = split(a["combine"], ',')
    fermion = a["fermion"]
    p = parse(Float64, a["param"])
    nf = parse(Int, a["nf"])
    nb = parse(Int, get(a, "bins", "20"))
    power = fermion == "wilson" ? nf : nf / 4
    col = column(fermion, p)
    rows = Vector{Tuple{Vector{Float64},Vector{Float64}}}()   # per chain: (P, log w)
    for f in files
        lines = filter(l -> !startswith(l, "#"), readlines(f))
        h = split(lines[1], ',')
        j = findfirst(==(col), h)
        j === nothing && error("$f has no column $col")
        data = [parse.(Float64, split(l, ',')) for l in lines[2:end]]
        push!(rows, ([d[2] for d in data], [power * d[j] for d in data]))
    end
    lmax = maximum(maximum(r[2]) for r in rows)
    # bins: (Σ w P, Σ w, Σ P, n) per bin
    bins = NTuple{4,Float64}[]
    allw = Float64[]
    for (P, lw) in rows
        w = exp.(lw .- lmax)
        append!(allw, w)
        n = length(P) ÷ nb
        for i in 1:nb
            r = (i-1)*n+1:i*n
            push!(bins, (sum(w[r] .* P[r]), sum(w[r]), sum(P[r]), n))
        end
    end
    B = length(bins)
    tot = reduce((x, y) -> x .+ y, bins)
    est(t) = t[1] / t[2]
    full = est(tot)
    jk = [est(tot .- b) for b in bins]
    err = sqrt((B - 1) / B * sum(abs2, jk .- sum(jk) / B))
    q = tot[3] / tot[4]
    jq = [(tot[3] - b[3]) / (tot[4] - b[4]) for b in bins]
    errq = sqrt((B - 1) / B * sum(abs2, jq .- sum(jq) / B))
    ess = sum(allw)^2 / sum(abs2, allw) / length(allw)
    lw = vcat([r[2] for r in rows]...)
    println("# reweighting: fermion=$fermion param=$p nf=$nf, chains = $(length(files)), measurements = $(length(allw)), bins = $B")
    @printf("# quenched <P> = %.6f(%d), effective sample size = %.3f, std of log w = %.3f\n",
        q, round(Int, 1e6errq), ess, sqrt(sum(abs2, lw .- sum(lw) / length(lw)) / length(lw)))
    @printf("plaquette = %.10f\nplaquette_error = %.10f\nquenched_plaquette = %.10f\nquenched_plaquette_error = %.10f\neffective_sample_fraction = %.4f\n",
        full, err, q, errq, ess)
end

haskey(a, "combine") ? combine(a) : chain(a)
