# X02 broken: Re tr without the 1/N.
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
    V = prod(gauge_lattice_size(U))
    return real(tr(work)) / (V * length(loops))
end
