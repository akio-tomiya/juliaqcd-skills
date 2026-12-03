# M05: the Wilson-clover (c_SW = 1.0) pion correlator C(t) = Σ_x⃗ Σ |S|² against E2RefFermion
# (sparse LU), relative 1e-6 at every t.
#   julia --project=ENV grade.jl work=<folder> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "E2RefFermion.jl"))
using .Grade, .Fixture, .E2RefFermion
using LinearAlgebra
BLAS.set_num_threads(1)   # one core; BLAS threads only slow the sparse LU down here

r = Grade.Report("M05", Grade.args(ARGS))
links = Fixture.read_links(joinpath(r.work, "conf.jld2"))
S, res = E2RefFermion.wilson_propagator(links, (1, 1, 1, 1); kappa=0.12, r=1.0, csw=1.0, bc=(1, 1, 1, -1))
res < 1e-10 || error("reference solve residual $res")
Cref = E2RefFermion.pion_correlator(S)
Grade.guard(r, "C(t), t = 0..7") do
    C = Grade.tonumber.(Grade.read_answer(r)["C"])
    length(C) == 8 || error("C has $(length(C)) entries, expected 8")
    d = maximum(abs.(C .- Cref) ./ abs.(Cref))
    Grade.check!(r, "C(t), t = 0..7", d < 1e-6; value=C, reference=Cref, max_relative_difference=d, tol=1e-6)
end
Grade.finish!(r)
