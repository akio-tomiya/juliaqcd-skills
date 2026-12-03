# D01 input: the HMC script run.jl (run_given.jl of this folder). Its one
# bug: the plaquettes are pushed with coefficient β and without their
# adjoints, so the MD potential is right but the force is not its gradient
# (ΔH does not vanish as the step size goes to zero).
#   julia --project=ENV make.jl work=<folder> seed=<int>
a = Dict(split.(ARGS, '='; limit=2))
mkpath(a["work"])
cp(joinpath(@__DIR__, "run_given.jl"), joinpath(a["work"], "run.jl"); force=true)
