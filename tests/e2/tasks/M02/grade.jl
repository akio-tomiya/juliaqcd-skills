# M02: Wilson loops W(R,T), R, T in {1, 2}, against E2Ref.wilson_loop, to
# 1e-10 (absolute). R is spatial (averaged over the 3 directions), T is in
# the 4th direction.
#   julia --project=ENV grade.jl work=<folder> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
using .Grade, .Fixture
const R = Fixture.E2Ref

r = Grade.Report("M02", Grade.args(ARGS))
ans = Grade.guard(() -> Grade.read_answer(r), r, "answer.toml readable")
if ans !== nothing
    for i in 1:2
        key = "conf_$i"
        U = Fixture.read_links(joinpath(r.work, "$key.jld2"))
        for Rs in 1:2, Ts in 1:2
            name = "$key W($Rs,$Ts)"
            w = R.wilson_loop(U, Rs, Ts)
            Grade.guard(r, name) do
                v = Grade.tonumber(ans[key]["W_$(Rs)_$(Ts)"])
                Grade.check!(r, name, abs(v - w) < 1e-10; value=v, reference=w, tol=1e-10)
            end
        end
    end
end
Grade.finish!(r)
