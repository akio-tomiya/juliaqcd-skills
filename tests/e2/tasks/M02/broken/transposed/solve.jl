# M02 broken: QCDMeasurements' value matrix read as [R, T] (it is [T, R]).
import JACC
JACC.@init_backend
using Gaugefields
using QCDMeasurements
using Printf

open("answer.toml", "w") do io
    for i in 1:2
        U = gauge_configuration((4, 4, 4, 6); colors=2, start=:cold, process_grid=(1, 1, 1, 1))
        load_configuration!(U, "conf_$i.jld2")
        m = WilsonLoopMeasurement(U; Tmax=2, Rmax=2)
        W = get_value(measure(m, U))
        println(io, "[conf_$i]")
        for R in 1:2, T in 1:2
            @printf(io, "W_%d_%d = %.17g\n", R, T, W[R, T])
        end
        println(io)
    end
end
