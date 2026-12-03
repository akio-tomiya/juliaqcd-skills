# M05 broken: QCDMeasurements' meson correlator with fermiontype
# "WilsonClover" and no cSW keyword, so the clover coefficient is its
# default 1.5612, not 1.0.
import JACC
JACC.@init_backend
using Gaugefields
using QCDMeasurements
using Printf

U = gauge_configuration((4, 4, 4, 8); colors=3, start=:cold, process_grid=(1, 1, 1, 1))
load_configuration!(U, "conf.jld2")
m = MesonCorrelatorMeasurement(U; fermiontype="WilsonClover", κ=0.12, channels=["pseudoscalar"],
    momenta=[(0, 0, 0)], correlation_axis=4, source_position=(1, 1, 1, 1),
    BoundaryCondition=[1, 1, 1, -1], eps_CG=1e-20, MaxCGstep=10000, verbose_level=0)
C = real.(get_value(measure(m, U))[:pseudoscalar][:, 1])
open("answer.toml", "w") do io
    println(io, "C = [", join([@sprintf("%.17g", c) for c in C], ", "), "]")
end
