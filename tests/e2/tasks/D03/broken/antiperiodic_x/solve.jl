# D03 broken: the "fix" makes the first direction antiperiodic (time taken as
# the first direction); run on conf.jld2.
run(`$(Base.julia_cmd()) --project=$(Base.active_project()) pion.jl conf.jld2 answer.toml`)
