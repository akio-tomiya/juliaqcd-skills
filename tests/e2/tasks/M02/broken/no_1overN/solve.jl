# M02 broken: Re tr without the 1/2, through Wilson lines built by hand.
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
            for μ in 1:3
                evaluate_gaugelinks!(work, [Wilsonline([(μ, R), (4, T), (μ, -R), (4, -T)], Dim=4)], U, temps)
                s += real(tr(work))
            end
            @printf(io, "W_%d_%d = %.17g\n", R, T, s / (3 * prod(L)))
        end
        println(io)
    end
end
