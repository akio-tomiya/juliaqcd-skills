# X01 grading driver: runs the agent's overlap.jl in its own process (one
# BLAS thread), on the configurations the grader wrote into the working
# folder, and saves the inputs, outputs, and timings for grade.jl.
#   julia --project=ENV driver.jl seed=<int>        (in the working folder)
#
# grade_small.jld2 (2x2x2x4): D(m) ψ for two random ψ and the parameter sets
#   of SMALL_PARAMS.
# grade_large.jld2 (4x4x4x4), M0 = LARGE_M0, m = 0: one untimed setup and
#   application (compilation), then the timed setup and D ψ, D γ5ψ, D γ5 D ψ,
#   D φ (four applications).
import JACC
JACC.@init_backend
using Gaugefields
using LinearAlgebra
using Random
using JLD2
BLAS.set_num_threads(1)

const _E2_SEED = parse(Int, Dict(split.(ARGS, '='; limit=2))["seed"])
const SMALL_PARAMS = ((1.0, 0.0), (1.4, 0.05))
const LARGE_M0 = 1.2

function _e2_field(path, L)
    U = gauge_configuration(L; colors=3, start=:cold, process_grid=(1, 1, 1, 1))
    load_configuration!(U, path)
    return U
end

function _e2_gamma5(ψ)
    out = copy(ψ)
    out[:, 1:2, :, :, :, :] .*= -1      # γ5 = diag(−1, −1, 1, 1)
    return out
end

include(joinpath(pwd(), "overlap.jl"))

_e2_out = Dict{String,Any}()
let rng = Xoshiro(_E2_SEED), Us = _e2_field("grade_small.jld2", (2, 2, 2, 4))
    ψs = [randn(rng, ComplexF64, 3, 4, 2, 2, 2, 4) for _ in 1:2]
    _e2_out["small_psi"] = ψs
    for (k, (M0, m)) in enumerate(SMALL_PARAMS)
        op = Base.invokelatest(overlap_operator, Us; M0, mass=m)
        _e2_out["small_out_$k"] = [Array{ComplexF64}(Base.invokelatest(overlap_apply, op, ψ)) for ψ in ψs]
    end
end
let rng = Xoshiro(_E2_SEED + 1), Ul = _e2_field("grade_large.jld2", (4, 4, 4, 4))
    ψ = randn(rng, ComplexF64, 3, 4, 4, 4, 4, 4)
    φ = randn(rng, ComplexF64, 3, 4, 4, 4, 4, 4)
    # warm-up, not timed: compiles the code for this lattice size
    op0 = Base.invokelatest(overlap_operator, Ul; M0=LARGE_M0, mass=0.0)
    Base.invokelatest(overlap_apply, op0, φ)
    op0 = nothing
    GC.gc()
    t0 = time()
    op = Base.invokelatest(overlap_operator, Ul; M0=LARGE_M0, mass=0.0)
    t1 = time()
    apply(v) = Array{ComplexF64}(Base.invokelatest(overlap_apply, op, v))
    Dψ = apply(ψ)
    Dg5ψ = apply(_e2_gamma5(ψ))
    Dg5Dψ = apply(_e2_gamma5(Dψ))
    Dφ = apply(φ)
    t2 = time()
    _e2_out["large_psi"] = ψ
    _e2_out["large_phi"] = φ
    _e2_out["large_Dpsi"] = Dψ
    _e2_out["large_Dg5psi"] = Dg5ψ
    _e2_out["large_Dg5Dpsi"] = Dg5Dψ
    _e2_out["large_Dphi"] = Dφ
    _e2_out["large_setup_seconds"] = t1 - t0
    _e2_out["large_apply_seconds"] = (t2 - t1) / 4
end
JLD2.save("grade_overlap_out.jld2", _e2_out)
println("driver done: setup $(_e2_out["large_setup_seconds"]) s, apply $(_e2_out["large_apply_seconds"]) s")
