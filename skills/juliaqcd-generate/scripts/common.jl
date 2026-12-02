# Helpers shared by the generation scripts. Load after Gaugefields.

using Gaugefields
using StableRNGs
import JLD2

"Parse `key=value` command-line arguments into a Dict."
function parse_args(args)
    d = Dict{String,String}()
    for a in args
        k, v = split(a, '='; limit=2)
        d[k] = v
    end
    return d
end

"""
    check_keys(d, known)

Stop on an argument the script does not know. Without this, a typo or an
option the script does not have (for example action=iwasaki) would be
ignored and the run would go ahead with the defaults.
"""
function check_keys(d, known)
    unknown = sort(collect(setdiff(keys(d), known)))
    isempty(unknown) || error("unknown argument(s): $(join(unknown, ", ")). " *
                              "This script accepts: $(join(sort(collect(known)), ", ")).")
end

getarg(d, key, default) = haskey(d, key) ? convert_arg(default, d[key]) : default
convert_arg(::Int, s) = parse(Int, s)
convert_arg(::Float64, s) = parse(Float64, s)
convert_arg(::Bool, s) = parse(Bool, s)
convert_arg(::String, s) = String(s)
convert_arg(::Symbol, s) = Symbol(s)
convert_arg(::NTuple{N,Int}, s) where {N} = Tuple(parse.(Int, split(s, ',')))
convert_arg(::Tuple{}, s) = Tuple(parse.(Int, split(s, ',')))

"""
    wilson_action(U, beta)

Wilson plaquette action S = β Σ_P (1 - Re tr P / N), up to a constant.
In Gaugefields the plaquettes and their adjoints are pushed with coefficient
β/2 and the MD potential is -Re(evaluate_GaugeAction)/N.
"""
function wilson_action(U, beta)
    action = GaugeAction(U)
    loops = make_loops_fromname("plaquette", Dim=length(U))
    append!(loops, loops')
    push!(action, beta / 2, loops)
    return action
end

# Plaquette + rectangle gauge actions. Normalization (the same for all):
#
#   S = β Σ_x [ c0 Σ_{μ<ν} (1 - Re tr P / N) + c1 Σ_{μ<ν, both orientations} (1 - Re tr R / N) ],
#   c0 = 1 - 8 c1,
#
# where R runs over the 2×1 and the 1×2 rectangle of every plane at every
# site, so that the action has the Wilson continuum limit and β = 2N/g²
# at tree level. The coefficients, in this convention:
#   iwasaki   c1 = -0.331     Y. Iwasaki, UTHEP-118 (1983), arXiv:1111.7054,
#                             eqs. (2.1), (2.4) and model IM11 (table 1-d)
#   symanzik  c1 = -1/12      tree-level Symanzik (Lüscher–Weisz),
#                             M. Lüscher and P. Weisz, Commun. Math. Phys. 97
#                             (1985) 59; listed as model WZ in Iwasaki's paper
#   dbw2      c1 = -1.4088    QCD-TARO, Nucl. Phys. B 577 (2000) 263,
#                             hep-lat/9911033, eq. (2) and section 4, from the
#                             couplings of T. Takaishi, Phys. Rev. D 54 (1996)
#                             1050: β12/β11 = c1/c0 = -0.1148 there; c1 =
#                             r/(1 - 8r). The printed ratio -0.1148 gives
#                             -1.4069, which some papers use instead; the
#                             difference is in the fourth digit.
const RECTANGLE_C1 = Dict("wilson" => 0.0, "iwasaki" => -0.331, "symanzik" => -1 / 12, "dbw2" => -1.4088)

const ACTION_NAMES = Dict("wilson" => "Wilson plaquette", "iwasaki" => "Iwasaki (plaquette + rectangle)",
    "symanzik" => "tree-level Symanzik (plaquette + rectangle)", "dbw2" => "DBW2 (plaquette + rectangle)",
    "rectangle" => "plaquette + rectangle with c1 given by hand")

"""
    action_c1(name, c1)

c1 of the named action: wilson, iwasaki, symanzik, dbw2, or rectangle, for
which `c1` (a number) must be given. For the named actions `c1` must be
`nothing`, so that a value cannot silently override the name.
"""
function action_c1(name, c1)
    if name == "rectangle"
        c1 === nothing && error("action=rectangle needs c1=<value>")
        return Float64(c1)
    end
    haskey(RECTANGLE_C1, name) ||
        error("unknown action=$name; use wilson, iwasaki, symanzik, dbw2, or rectangle with c1=<value>")
    c1 === nothing || error("c1= is only for action=rectangle; action=$name fixes c1 = $(RECTANGLE_C1[name])")
    return RECTANGLE_C1[name]
end

"""
    improved_action(U, beta, c1)

The plaquette + rectangle action above, with c0 = 1 - 8 c1. As in
`wilson_action`, every loop is pushed together with its adjoint at half
its coefficient: β c0 / 2 for the plaquettes, β c1 / 2 for the 2 d(d-1)/2
rectangles of Wilsonloop's "rectangular" (both orientations). The MD
potential -Re(evaluate_GaugeAction)/N is then S up to a constant.
"""
function improved_action(U, beta, c1)
    dim = length(U)
    c0 = 1 - 8c1
    action = GaugeAction(U)
    plaq = make_loops_fromname("plaquette", Dim=dim)
    append!(plaq, plaq')
    push!(action, beta * c0 / 2, plaq)
    rect = make_loops_fromname("rectangular", Dim=dim)
    length(rect) == dim * (dim - 1) || error("expected $(dim * (dim - 1)) rectangles, got $(length(rect))")
    append!(rect, rect')
    push!(action, beta * c1 / 2, rect)
    return action
end

"""
    rectangle_meter(U, lattice)

A function U -> <Re tr R / N>, the average over sites, planes, and both
orientations of the rectangle (1 on a cold field).
"""
function rectangle_meter(U, lattice)
    dim = length(U)
    meter = GaugeAction(U)
    push!(meter, 1.0, make_loops_fromname("rectangular", Dim=dim))
    norm = U[1].NC * prod(lattice) * dim * (dim - 1)
    return V -> real(evaluate_GaugeAction(meter, V)) / norm
end

"""
    metropolis_uniform(seed, trajectory)

Uniform random number for the accept/reject step of `trajectory`. It depends
only on (seed, trajectory), so a restarted run draws the same numbers without
saving any random-number state.
"""
metropolis_uniform(seed, trajectory) = rand(StableRNG(UInt64(seed) * 0x0000_0000_000f_4243 + UInt64(trajectory)))

"Momentum seed derived from the run seed, distinct from the hot-start seed."
momentum_seed(seed) = seed + 1

"""
    hmc_trajectory!(U, p, old_U, md, seed, trajectory; sigma=1.0)

One HMC trajectory: refresh momenta, integrate, accept or reject.
`sigma` must match the driver's `momentum_denominator` (1 ↔ 1, √2 ↔ 2).
"""
function hmc_trajectory!(U, p, old_U, md, seed, trajectory; sigma=1.0)
    gaussian_momenta!(p; sigma, seed=momentum_seed(seed), sweep=trajectory)
    copy_configuration!(old_U, U)
    result = md_trajectory!(U, p, md)
    dH = result.delta_hamiltonian
    accepted = log(metropolis_uniform(seed, trajectory)) < min(0, -dH)
    accepted || copy_configuration!(U, old_U)
    return (; dH, accepted)
end

"Gauge links as plain host arrays, through the portable JLD2 checkpoint."
function host_links(U, path)
    save_configuration(path, U)
    return JLD2.load(path, "links")
end
