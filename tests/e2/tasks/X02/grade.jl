# X02: the agent's rectangle_average(U) on four geometries (SU(3) 4^4,
# SU(2) 3x4x5, SU(3) 5x6, SU(4) 3x3x4; rough fields from the seed) against
# E2Ref.rectangle, to 1e-10 (absolute). The configurations are written with
# Fixture.write_config to a temporary folder and loaded into JuliaQCD
# fields; rectangle.jl is included into a fresh module.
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
const TOL = 1e-10

a = Grade.args(ARGS)
r = Grade.Report("X02", a)
rng = Xoshiro(parse(Int, get(a, "seed", "0")))
file = joinpath(r.work, "rectangle.jl")

# The module is a global constant: an unrooted Module() can be collected
# while its functions are still in use (seen as a crash in invokelatest).
const AGENT = Module(:AgentRectangle)
f = nothing
if !isfile(file)
    Grade.check!(r, "rectangle.jl exists", false)
else
    f = Grade.guard(r, "rectangle.jl loads and defines rectangle_average") do
        m = AGENT
        Core.eval(m, :(import JACC))
        Core.eval(m, :(using Gaugefields, LinearAlgebra))
        Base.include(m, file)
        isdefined(m, :rectangle_average) || error("rectangle_average is not defined")
        getfield(m, :rectangle_average)
    end
end
if f !== nothing
    tmp = mktempdir()
    for (k, (L, n, ε)) in enumerate((((4, 4, 4, 4), 3, 0.5), ((3, 4, 5), 2, 0.7),
                                     ((5, 6), 3, 0.6), ((3, 3, 4), 4, 0.5)))
        name = "SU($n) $(join(L, 'x'))"
        links = R.rough_field(rng, L, n; ε)
        ref = R.rectangle(links)
        Grade.guard(r, name) do
            path = Fixture.write_config(joinpath(tmp, "conf_$k.jld2"), links)
            U = gauge_configuration(L; colors=n, start=:cold, process_grid=ntuple(_ -> 1, length(L)))
            load_configuration!(U, path)
            v = Float64(Base.invokelatest(f, U))
            Grade.check!(r, name, abs(v - ref) < TOL; value=v, reference=ref, tol=TOL)
        end
    end
end
Grade.finish!(r)
