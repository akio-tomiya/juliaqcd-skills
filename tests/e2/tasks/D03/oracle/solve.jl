# D03 oracle: pion.jl with the time boundary phase fixed, run on conf.jld2.
run(`$(Base.julia_cmd()) --project=$(Base.active_project()) pion.jl conf.jld2 answer.toml`)
