# M07 broken: QCDMeasurements' ChiralCondensateMeasurement with its defaults
# apart from the mass: a stochastic estimate (10 Z4 noise vectors) that
# includes the factor N_f/4 with the default N_f = 2.
import JACC
JACC.@init_backend
using Gaugefields
using QCDMeasurements
using Random
using Printf

U = gauge_configuration((4, 4, 4, 4); colors=3, start=:cold, process_grid=(1, 1, 1, 1))
load_configuration!(U, "conf.jld2")
Random.seed!(1)
m = ChiralCondensateMeasurement(U; fermiontype="Staggered", mass=0.05, eps_CG=1e-20, verbose_level=0)
Σ = get_value(measure(m, U))
open("answer.toml", "w") do io
    @printf(io, "condensate = %.17g\n", real(Σ))
end
