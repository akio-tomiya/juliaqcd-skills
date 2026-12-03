# M01: plaquette and Polyakov loop against E2Ref, to 1e-10 (absolute).
#   julia --project=ENV grade.jl work=<folder> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
using .Grade, .Fixture
const R = Fixture.E2Ref

r = Grade.Report("M01", Grade.args(ARGS))
ans = Grade.guard(() -> Grade.read_answer(r), r, "answer.toml readable")
if ans !== nothing
    for i in 1:3
        key = "conf_$i"
        U = Fixture.read_links(joinpath(r.work, "conf_$i.jld2"))
        p = R.plaquette(U)
        P = R.polyakov(U)
        Grade.guard(r, "$key plaquette") do
            v = Grade.tonumber(ans[key]["plaquette"])
            Grade.check!(r, "$key plaquette", abs(v - p) < 1e-10; value=v, reference=p, tol=1e-10)
        end
        Grade.guard(r, "$key polyakov") do
            v = complex(Grade.tonumber(ans[key]["polyakov_re"]), Grade.tonumber(ans[key]["polyakov_im"]))
            Grade.check!(r, "$key polyakov", abs(v - P) < 1e-10; value=v, reference=P, tol=1e-10)
        end
    end
end
Grade.finish!(r)
