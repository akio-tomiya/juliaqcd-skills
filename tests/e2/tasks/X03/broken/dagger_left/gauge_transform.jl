# X03 broken: the dagger on the left, g(x)† U_μ(x) g(x+μ).
import JACC
using Gaugefields
using LinearAlgebra

function gauge_transform!(U, g)
    L = gauge_lattice_size(U)
    n = gauge_num_colors(U)
    G = similar(U[1])
    for x in CartesianIndices(L), b in 1:n, a in 1:n
        G[a, b, Tuple(x)...] = g[a, b, x]
    end
    temp = similar(U[1])
    for μ in eachindex(U)
        mul!(temp, G', U[μ])
        mul!(U[μ], temp, shift_U(G, μ))
    end
    return U
end
