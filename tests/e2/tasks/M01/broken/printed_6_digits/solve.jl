# M01 broken: right numbers, printed with 6 digits.
import JACC
JACC.@init_backend
using Gaugefields
using Printf

open("answer.toml", "w") do io
    for i in 1:3
        U = gauge_configuration((4, 4, 4, 8); colors=3, start=:cold, process_grid=(1, 1, 1, 1))
        load_configuration!(U, "conf_$i.jld2")
        p = measure_plaquette(U)
        P = measure_polyakov_loop(U)
        @printf(io, "[conf_%d]\nplaquette = %.6f\npolyakov_re = %.6f\npolyakov_im = %.6f\n\n", i, p, real(P), imag(P))
    end
end
