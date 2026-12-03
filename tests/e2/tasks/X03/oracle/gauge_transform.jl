# X03 oracle: g(x) copied into a JuliaQCD link field G, then
# U_μ ← G U_μ (shifted G)† with Gaugefields' field products.
import JACC
using Gaugefields
using LinearAlgebra

function gauge_transform!(U, g)
    L = gauge_lattice_size(U)
    n = gauge_num_colors(U)
    size(g) == (n, n, L...) || throw(DimensionMismatch("g has size $(size(g)), expected $((n, n, L...))"))
    G = similar(U[1])
    for x in CartesianIndices(L), b in 1:n, a in 1:n
        G[a, b, Tuple(x)...] = g[a, b, x]
    end
    temp = similar(U[1])
    for μ in eachindex(U)
        mul!(temp, G, U[μ])                       # g(x) U_μ(x)
        mul!(U[μ], temp, shift_U(G, μ)')          # … g(x+μ)†
    end
    return U
end
