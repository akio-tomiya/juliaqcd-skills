# P02 input: the pre-v1 HMC script legacy_hmc.jl (copied as is).
#   julia --project=ENV make.jl work=<folder> seed=<int>
a = Dict(split.(ARGS, '='; limit=2))
mkpath(a["work"])
cp(joinpath(@__DIR__, "legacy_hmc.jl"), joinpath(a["work"], "legacy_hmc.jl"); force=true)
