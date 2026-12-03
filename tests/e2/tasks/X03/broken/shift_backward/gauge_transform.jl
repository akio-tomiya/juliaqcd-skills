# X03 broken: links moved through a JLD2 round trip, with circshift in the
# wrong direction, so the right factor is g(x−μ)† instead of g(x+μ)†.
import JACC
using Gaugefields
using LinearAlgebra
using JLD2

function gauge_transform!(U, g)
    path = tempname() * ".jld2"
    save_configuration(path, U)
    data = JLD2.load(path)
    links = data["links"]
    d = length(U)
    L = gauge_lattice_size(U)
    for μ in 1:d
        gs = circshift(g, ntuple(i -> i == μ + 2 ? 1 : 0, d + 2))
        for x in CartesianIndices(L)
            links[μ][:, :, x] = g[:, :, x] * links[μ][:, :, x] * gs[:, :, x]'
        end
    end
    data["links"] = links
    jldopen(path, "w") do f
        for (k, v) in data
            f[k] = v
        end
    end
    load_configuration!(U, path)
    rm(path)
    return U
end
