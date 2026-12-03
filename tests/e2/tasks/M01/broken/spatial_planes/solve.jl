# M01 broken: the plaquette averaged over the three spatial planes only.
using LinearAlgebra, JLD2
import JACC
JACC.@init_backend
using Gaugefields
using Printf

open("answer.toml", "w") do io
    for i in 1:3
        U = gauge_configuration((4, 4, 4, 8); colors=3, start=:cold, process_grid=(1, 1, 1, 1))
        load_configuration!(U, "conf_$i.jld2")
        L = JLD2.load("conf_$i.jld2", "links")
        sh(x, μ) = (y = collect(x); y[μ] = mod1(y[μ] + 1, size(L[1], 2 + μ)); CartesianIndex(Tuple(y)))
        p = 0.0
        for μ in 1:3, ν in μ+1:3, x in CartesianIndices(size(L[1])[3:end])
            p += real(tr(L[μ][:, :, x] * L[ν][:, :, sh(x, μ)] * L[μ][:, :, sh(x, ν)]' * L[ν][:, :, x]')) / 3
        end
        p /= 3 * prod(size(L[1])[3:end])
        P = measure_polyakov_loop(U)
        @printf(io, "[conf_%d]\nplaquette = %.17g\npolyakov_re = %.17g\npolyakov_im = %.17g\n\n", i, p, real(P), imag(P))
    end
end
