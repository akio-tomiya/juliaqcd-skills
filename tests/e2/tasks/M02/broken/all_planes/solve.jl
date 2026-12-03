# M02 broken: R × T loops averaged over all 12 ordered planes (μ, ν), μ ≠ ν,
# instead of R spatial and T in the t direction.
import JACC
JACC.@init_backend
using Gaugefields
using Wilsonloop
using LinearAlgebra
using Printf

L = (4, 4, 4, 6)
open("answer.toml", "w") do io
    for i in 1:2
        U = gauge_configuration(L; colors=2, start=:cold, process_grid=(1, 1, 1, 1))
        load_configuration!(U, "conf_$i.jld2")
        work = similar(U[1])
        temps = [similar(U[1]) for _ in 1:4]
        println(io, "[conf_$i]")
        for R in 1:2, T in 1:2
            s = 0.0
            n = 0
            for μ in 1:4, ν in 1:4
                μ == ν && continue
                evaluate_gaugelinks!(work, [Wilsonline([(μ, R), (ν, T), (μ, -R), (ν, -T)], Dim=4)], U, temps)
                s += real(tr(work))
                n += 1
            end
            @printf(io, "W_%d_%d = %.17g\n", R, T, s / (2 * n * prod(L)))
        end
        println(io)
    end
end
