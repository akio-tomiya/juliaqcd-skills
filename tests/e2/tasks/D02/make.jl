# D02 input: the HMC script run.jl (run_given.jl of this folder). Its one
# bug: the driver uses momentum_denominator = 2 (kinetic term p²/4) while the
# momenta are drawn with variance 1, not 2. The dynamics conserve H, so the
# acceptance is good, but the chain does not sample exp(−S).
#   julia --project=ENV make.jl work=<folder> seed=<int>
a = Dict(split.(ARGS, '='; limit=2))
mkpath(a["work"])
cp(joinpath(@__DIR__, "run_given.jl"), joinpath(a["work"], "run.jl"); force=true)
