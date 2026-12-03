# X03: the agent's gauge_transform!(U, g) on two geometries (SU(3) 4^4,
# SU(2) 4x3x5; rough fields and random SU(N) g(x) from the seed). Checks per
# geometry: the links read back with save_configuration equal
# E2Ref.gauge_transform to 1e-12 (absolute, every matrix element), and
# measure_plaquette of the transformed field equals the E2Ref plaquette of
# the original links to 1e-12 (gauge invariance, a consistent field).
#   julia --project=ENV grade.jl work=<folder> seed=<int> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
using .Grade, .Fixture
import JACC
JACC.@init_backend
using Gaugefields
using LinearAlgebra
using Random
const R = Fixture.E2Ref
const TOL = 1e-12

a = Grade.args(ARGS)
r = Grade.Report("X03", a)
rng = Xoshiro(parse(Int, get(a, "seed", "0")))
file = joinpath(r.work, "gauge_transform.jl")

# The module is a global constant: an unrooted Module() can be collected
# while its functions are still in use (seen as a crash in invokelatest).
const AGENT = Module(:AgentGaugeTransform)
f = nothing
if !isfile(file)
    Grade.check!(r, "gauge_transform.jl exists", false)
else
    f = Grade.guard(r, "gauge_transform.jl loads and defines gauge_transform!") do
        m = AGENT
        Core.eval(m, :(import JACC))
        Core.eval(m, :(using Gaugefields, LinearAlgebra))
        Base.include(m, file)
        isdefined(m, :gauge_transform!) || error("gauge_transform! is not defined")
        getfield(m, :gauge_transform!)
    end
end
if f !== nothing
    tmp = mktempdir()
    for (k, (L, n)) in enumerate((((4, 4, 4, 4), 3), ((4, 3, 5), 2)))
        name = "SU($n) $(join(L, 'x'))"
        links = R.rough_field(rng, L, n; ε=0.6)
        g = R.random_gauge(rng, L, n)
        ref = R.gauge_transform(links, g)
        Grade.guard(r, "$name: links") do
            path = Fixture.write_config(joinpath(tmp, "conf_$k.jld2"), links)
            U = gauge_configuration(L; colors=n, start=:cold, process_grid=ntuple(_ -> 1, length(L)))
            load_configuration!(U, path)
            Base.invokelatest(f, U, copy(g))
            out = joinpath(tmp, "out_$k.jld2")
            save_configuration(out, U)
            V = Fixture.read_links(out)
            dmax = R.maxdiff(V, ref)
            Grade.check!(r, "$name: links", dmax < TOL; value=dmax, tol=TOL)
            p = measure_plaquette(U)
            pref = R.plaquette(links)
            Grade.check!(r, "$name: plaquette unchanged", abs(p - pref) < TOL; value=p, reference=pref, tol=TOL)
        end
    end
end
Grade.finish!(r)
