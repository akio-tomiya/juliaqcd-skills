# M03 broken: the measurement's default (plaquette) topological charge.
# Otherwise as the oracle.
import JACC
JACC.@init_backend
using Gaugefields
using QCDMeasurements
using Printf

open("answer.toml", "w") do io
    for i in 1:2
        U = gauge_configuration((4, 4, 4, 4); colors=3, start=:cold, process_grid=(1, 1, 1, 1))
        load_configuration!(U, "conf_$i.jld2")
        e = action_density(U; method="clover")
        E = sum(e) / length(e)
        Q = get_value(measure(TopologicalChargeMeasurement(U), U))["plaquette"]
        @printf(io, "[conf_%d]\nenergy_density = %.17g\ntopological_charge = %.17g\n\n", i, E, Q)
    end
end
