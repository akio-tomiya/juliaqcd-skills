# Writes gauge configurations in the JuliaQCD v1 JLD2 format, for the input
# makers (make.jl) of E2. Needs the E2 environment (Gaugefields, JLD2).
#
#   include(joinpath(@__DIR__, "..", "..", "lib", "Fixture.jl"))
#   Fixture.write_config(path, links)   # links[μ]: n × n × L₁ × … × L_d
#
# The file is made by Gaugefields' own save_configuration on a field of the
# right size and colors, and then its "links" entry is replaced; reading it
# back with load_configuration! must give the same plaquette as E2Ref.
module Fixture

import JACC
JACC.@init_backend
using Gaugefields
using JLD2
include(joinpath(@__DIR__, "E2Ref.jl"))
using .E2Ref

function write_config(path, links)
    L = Tuple(size(links[1])[3:end])
    n = size(links[1], 1)
    d = length(L)
    U = gauge_configuration(L; colors=n, start=:cold, process_grid=ntuple(_ -> 1, d))
    save_configuration(path, U)
    data = JLD2.load(path)
    haskey(data, "links") || error("no links entry in the JLD2 written by save_configuration")
    data["links"] = [Array{ComplexF64}(A) for A in links]
    JLD2.jldopen(path, "w") do f
        for (k, v) in data
            f[k] = v
        end
    end
    V = gauge_configuration(L; colors=n, start=:cold, process_grid=ntuple(_ -> 1, d))
    load_configuration!(V, path)
    p = measure_plaquette(V)
    abs(p - E2Ref.plaquette(links)) < 1e-12 || error("written configuration reads back with plaquette $p, expected $(E2Ref.plaquette(links))")
    return path
end

"Links from a JuliaQCD v1 JLD2 configuration file (no Gaugefields needed)."
read_links(path) = [Array{ComplexF64}(A) for A in JLD2.load(path, "links")]

end
