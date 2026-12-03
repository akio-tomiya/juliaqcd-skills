# Tests of E2Ref: internal consistency, and agreement with the reference
# implementations shipped in the skills (LatticeReference.jl), which were
# written separately. Standard library only; about a minute.
#
#   julia tests/e2/lib/test_E2Ref.jl
include(joinpath(@__DIR__, "E2Ref.jl"))
include(joinpath(@__DIR__, "..", "..", "..", "skills", "juliaqcd-measure", "scripts", "LatticeReference.jl"))
using .E2Ref
using LinearAlgebra
using Random
const LR = LatticeReference

fails = 0
function report(name, ok, msg="")
    global fails
    println(ok ? "PASS  " : "FAIL  ", name, isempty(msg) ? "" : "  ($msg)")
    ok || (fails += 1)
end

rng = Xoshiro(7)
for (L, n) in (((4, 4, 4, 6), 3), ((3, 4, 5), 2), ((4, 3, 3, 5), 2))
    U = E2Ref.rough_field(rng, L, n; ε=0.7)
    F = LR.from_host(U)
    tag = "$(n) $(join(L, 'x'))"
    report("plaquette $tag", abs(E2Ref.plaquette(U) - LR.plaquette(F)) < 1e-13)
    for (R, T) in ((1, 1), (1, 2), (2, 1), (2, 2))
        report("W($R,$T) $tag", abs(E2Ref.wilson_loop(U, R, T) - LR.wilson_loop(F, R, T)) < 1e-13)
    end
    report("rectangle $tag", abs(E2Ref.rectangle(U) - LR.rectangle(F)) < 1e-13)
    if length(L) == 4
        report("energy clover $tag", abs(E2Ref.energy_clover(U) - LR.energy_clover(F)) < 1e-12)
        report("Q clover $tag", abs(E2Ref.topological_charge(U) - LR.topological_charge_clover(F)) < 1e-12)
    end
    # gauge invariance
    g = E2Ref.random_gauge(rng, L, n)
    V = E2Ref.gauge_transform(U, g)
    report("gauge invariance plaquette, rectangle, polyakov $tag",
        abs(E2Ref.plaquette(V) - E2Ref.plaquette(U)) < 1e-13 &&
        abs(E2Ref.rectangle(V) - E2Ref.rectangle(U)) < 1e-13 &&
        abs(E2Ref.polyakov(V) - E2Ref.polyakov(U)) < 1e-13)
    # cold field
    C = E2Ref.cold_field(L, n)
    report("cold field $tag", E2Ref.plaquette(C) ≈ 1 && E2Ref.polyakov(C) ≈ 1 && E2Ref.rectangle(C) ≈ 1)
    # the local action of a link equals the change of the total action
    for c1 in (0.0, -0.331)
        beta = 2.3
        loops = E2Ref.loops_through(length(L), 2, c1)
        x = CartesianIndex(ntuple(i -> 2, length(L)))
        old = Matrix(U[2][:, :, x])
        new = E2Ref.near_identity(rng, n, 0.8) * old
        Sl_old = E2Ref.local_action(U, 2, x, old, beta, 1 - 8c1, c1, loops)
        Sl_new = E2Ref.local_action(U, 2, x, new, beta, 1 - 8c1, c1, loops)
        St_old = E2Ref.total_action(U, beta; c1)
        U2 = deepcopy(U)
        U2[2][:, :, x] = new
        St_new = E2Ref.total_action(U2, beta; c1)
        d = (Sl_new - Sl_old) - (St_new - St_old)
        report("local action c1=$c1 $tag", abs(d) < 1e-10, "Δ = $d")
    end
end

# Polyakov loop against a direct product
U = E2Ref.rough_field(rng, (3, 3, 3, 5), 3)
P = sum(tr(prod(U[4][:, :, i, j, k, t] for t in 1:5)) / 3 for i in 1:3, j in 1:3, k in 1:3) / 27
report("polyakov direct", abs(E2Ref.polyakov(U) - P) < 1e-13)

# Metropolis against the skills' Metropolis: SU(2) 4^3, beta = 2.0, Wilson
let
    U = E2Ref.cold_field((4, 4, 4), 2)
    r = Xoshiro(11)
    for _ in 1:100
        E2Ref.metropolis_sweep!(U, 2.0, r)
    end
    xs = Float64[]
    for _ in 1:1500
        E2Ref.metropolis_sweep!(U, 2.0, r)
        push!(xs, E2Ref.plaquette(U))
    end
    F = LR.cold_field((4, 4, 4), 2)
    r2 = Xoshiro(12)
    for _ in 1:100
        LR.metropolis_sweep!(F, 2.0, 0.0, r2)
    end
    ys = Float64[]
    for _ in 1:1500
        LR.metropolis_sweep!(F, 2.0, 0.0, r2)
        push!(ys, LR.plaquette(F))
    end
    bm(x) = (b = [sum(x[(i-1)*75+1:i*75]) / 75 for i in 1:20]; m = sum(b) / 20; (m, sqrt(sum(abs2, b .- m) / 380)))
    (a, ea), (b, eb) = bm(xs), bm(ys)
    z = (a - b) / hypot(ea, eb)
    report("metropolis SU(2) 4^3 beta=2: E2Ref vs skills' reference", abs(z) < 4,
        "$(round(a, digits=5))±$(round(ea, digits=5)) vs $(round(b, digits=5))±$(round(eb, digits=5)), $(round(z, digits=1))σ")
end

println(fails == 0 ? "ALL PASS" : "$fails FAILED")
exit(fails == 0 ? 0 : 1)
