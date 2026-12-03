# M07: (1/V) Tr D⁻¹ of the staggered operator against E2RefFermion (dense
# inverse), relative 1e-8.
#   julia --project=ENV grade.jl work=<folder> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "E2RefFermion.jl"))
using .Grade, .Fixture, .E2RefFermion
using LinearAlgebra
BLAS.set_num_threads(1)   # graders run on one core

r = Grade.Report("M07", Grade.args(ARGS))
links = Fixture.read_links(joinpath(r.work, "conf.jld2"))
c = E2RefFermion.staggered_condensate(links; mass=0.05, bc=(1, 1, 1, -1))
abs(imag(c)) < 1e-12 || error("reference trace is not real: $c")
ref = real(c)
Grade.guard(r, "condensate") do
    v = Grade.tonumber(Grade.read_answer(r)["condensate"])
    d = Grade.reldiff(v, ref)
    Grade.check!(r, "condensate", d < 1e-8; value=v, reference=ref, relative_difference=d, tol=1e-8)
end
Grade.finish!(r)
