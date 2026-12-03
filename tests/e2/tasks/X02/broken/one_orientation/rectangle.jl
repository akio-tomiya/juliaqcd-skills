# X02 broken: only the loops of length 2 in μ (μ < ν), not the 1 × 2 ones.
import JACC
using Gaugefields
using Wilsonloop
using LinearAlgebra

function rectangle_average(U)
    d = length(U)
    loops = [Wilsonline([(μ, 2), (ν, 1), (μ, -2), (ν, -1)], Dim=d) for μ in 1:d for ν in μ+1:d]
    work = similar(U[1])
    temps = [similar(U[1]) for _ in 1:4]
    evaluate_gaugelinks!(work, loops, U, temps)
    n = gauge_num_colors(U)
    V = prod(gauge_lattice_size(U))
    return real(tr(work)) / (n * V * length(loops))
end
