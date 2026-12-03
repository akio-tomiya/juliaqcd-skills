# P01: run the port on the two example configurations.
run(`$(Base.julia_cmd()) --project=$(Base.active_project()) measure_v1.jl conf_1.jld2 conf_2.jld2`)
