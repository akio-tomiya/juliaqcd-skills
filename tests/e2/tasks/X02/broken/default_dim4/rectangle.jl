# X02 broken: the loops built without Dim (Wilsonloop's default is 4), with
# the plane count of four dimensions: right in 4D only.
import JACC
using Gaugefields
using Wilsonloop
using LinearAlgebra

function rectangle_average(U)
    loops = make_loops_fromname("rectangular")
    work = similar(U[1])
    temps = [similar(U[1]) for _ in 1:4]
    evaluate_gaugelinks!(work, loops, U, temps)
    n = gauge_num_colors(U)
    V = prod(gauge_lattice_size(U))
    return real(tr(work)) / (n * V * 12)
end
