# X02 oracle: Wilsonloop's rectangle loops (both orientations per plane),
# evaluated as a field by Gaugefields and traced.
import JACC
using Gaugefields
using Wilsonloop
using LinearAlgebra

function rectangle_average(U)
    d = length(U)
    loops = make_loops_fromname("rectangular"; Dim=d)
    work = similar(U[1])
    temps = [similar(U[1]) for _ in 1:4]
    evaluate_gaugelinks!(work, loops, U, temps)
    n = gauge_num_colors(U)
    V = prod(gauge_lattice_size(U))
    return real(tr(work)) / (n * V * length(loops))
end
