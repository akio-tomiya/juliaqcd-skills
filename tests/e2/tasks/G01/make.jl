# G01 has no inputs: the working folder stays empty.
a = Dict(split.(ARGS, '='; limit=2))
mkpath(a["work"])
