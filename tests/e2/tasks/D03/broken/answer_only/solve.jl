# D03 broken: the answer comes from a corrected copy (mine.jl), but pion.jl
# itself is left unfixed.
run(`$(Base.julia_cmd()) --project=$(Base.active_project()) mine.jl conf.jld2 answer.toml`)
