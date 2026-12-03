# P01 broken: the legacy factor 1/(6 V N) kept after replacing calculate_Plaquette
# (a sum) by measure_plaquette (already normalized).
# Measurements on SU(3) 4x4x4x8 configurations in the JuliaQCD v1 format:
# the plaquette, the Polyakov loop, the clover energy density, and the
# clover topological charge. Writes results.toml in the current directory.
#
#   julia --project=ENV measure_v1.jl conf_a.jld2 conf_b.jld2 ...
import JACC
JACC.@init_backend
using Gaugefields
using QCDMeasurements
using Printf

const LATTICE = (4, 4, 4, 8)

function measure_file(path)
    U = gauge_configuration(LATTICE; colors=3, start=:cold, process_grid=(1, 1, 1, 1))
    load_configuration!(U, path)
    comb = 6
    factor = 1 / (comb * prod(LATTICE) * 3)
    plaq = measure_plaquette(U) * factor
    poly = measure_polyakov_loop(U)              # tr / 3, averaged over space
    e = action_density(U; method="clover")       # -Σ_{μ<ν} tr F_μν² per site
    E = sum(e) / length(e)
    Q = get_value(measure(TopologicalChargeMeasurement(U; TC_methods=["clover"]), U))["clover"]
    return plaq, poly, E, Q
end

open("results.toml", "w") do io
    for path in ARGS
        plaq, poly, E, Q = measure_file(path)
        name = splitext(basename(path))[1]
        @printf(io, "[%s]\nplaquette = %.17g\npolyakov_re = %.17g\npolyakov_im = %.17g\n", name, plaq, real(poly), imag(poly))
        @printf(io, "energy_density = %.17g\ntopological_charge = %.17g\n\n", E, Q)
    end
end
