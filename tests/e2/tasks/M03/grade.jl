# M03: clover energy density and clover topological charge against
# E2Ref.energy_clover and E2Ref.topological_charge, to 1e-9 (absolute).
#   julia --project=ENV grade.jl work=<folder> [json=<report.json>]
include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
include(joinpath(@__DIR__, "..", "..", "lib", "E2Ref.jl"))
using .Grade, .E2Ref
using JLD2
const R = E2Ref
const TOL = 1e-9

r = Grade.Report("M03", Grade.args(ARGS))
ans = Grade.guard(() -> Grade.read_answer(r), r, "answer.toml readable")
if ans !== nothing
    for i in 1:2
        key = "conf_$i"
        U = [Array{ComplexF64}(A) for A in JLD2.load(joinpath(r.work, "$key.jld2"), "links")]
        for (name, f, k) in (("E", R.energy_clover, "energy_density"), ("Q", R.topological_charge, "topological_charge"))
            ref = f(U)
            Grade.guard(r, "$key $name") do
                v = Grade.tonumber(ans[key][k])
                Grade.check!(r, "$key $name", abs(v - ref) < TOL; value=v, reference=ref, tol=TOL)
            end
        end
    end
end
Grade.finish!(r)
