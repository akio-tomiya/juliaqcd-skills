# Helpers shared by the graders and the input makers of E2. Standard library
# only (TOML, Printf, Random).
#
#   include(joinpath(@__DIR__, "..", "..", "lib", "Grade.jl"))
#   a = Grade.args(ARGS)                  # key=value pairs; work= is required
#   r = Grade.Report("M01", a)
#   Grade.check!(r, "plaquette conf_1", ok; value=x, reference=y, tol=1e-10)
#   Grade.finish!(r)                      # prints, writes json=, exits 0 or 1
#
# A grader never throws past finish!: an unreadable answer is a failed check
# with the error as its message (Grade.guard).
module Grade

using Printf
using TOML

"Parse key=value arguments into a Dict{String,String}."
function args(argv)
    d = Dict{String,String}()
    for s in argv
        k, v = split(s, '='; limit=2)
        d[String(k)] = String(v)
    end
    haskey(d, "work") || error("work=<working folder> is required")
    return d
end

mutable struct Report
    task::String
    work::String
    json::String
    checks::Vector{Dict{String,Any}}
end

Report(task, a) = Report(task, a["work"], get(a, "json", ""), Dict{String,Any}[])

"Record one check. Extra keyword values (numbers, strings) go to the JSON."
function check!(r::Report, name, ok::Bool; message="", kw...)
    d = Dict{String,Any}("name" => name, "pass" => ok, "message" => message)
    for (k, v) in kw
        d[string(k)] = v isa Complex ? [real(v), imag(v)] : v
    end
    push!(r.checks, d)
    @printf("%s  %s%s\n", ok ? "PASS" : "FAIL", name, isempty(message) ? "" : "  ($message)")
    return ok
end

"Run f(); on an exception record a failed check `name` and return nothing."
function guard(f, r::Report, name)
    try
        return f()
    catch e
        msg = sprint(showerror, e)
        check!(r, name, false; message=first(msg, 300))
        return nothing
    end
end

passed(r::Report) = !isempty(r.checks) && all(c -> c["pass"], r.checks)

function json_string(x)
    x isa AbstractString && return "\"" * escape_string(x) * "\""
    x isa Bool && return x ? "true" : "false"
    x isa Integer && return string(x)
    x isa AbstractFloat && return isfinite(x) ? repr(Float64(x)) : "null"
    x isa Nothing && return "null"
    x isa AbstractVector && return "[" * join(json_string.(x), ",") * "]"
    x isa AbstractDict && return "{" * join(["\"$k\":" * json_string(v) for (k, v) in sort(collect(x); by=first)], ",") * "}"
    return json_string(string(x))
end

"Print the verdict, write the JSON report if json= was given, exit."
function finish!(r::Report)
    ok = passed(r)
    println(ok ? "TASK PASS" : "TASK FAIL", "  ", r.task, "  (",
        count(c -> c["pass"], r.checks), "/", length(r.checks), " checks)")
    if !isempty(r.json)
        open(r.json, "w") do io
            print(io, json_string(Dict("task" => r.task, "pass" => ok, "checks" => r.checks)))
        end
    end
    exit(ok ? 0 : 1)
end

"Read the agent's TOML answer file (relative to the working folder)."
read_answer(r::Report, file="answer.toml") = TOML.parsefile(joinpath(r.work, file))

"A number from a TOML value: Float, Int, or a numeric string."
tonumber(x::Real) = Float64(x)
tonumber(x::AbstractString) = parse(Float64, x)

"A complex number given as [re, im] or as separate keys."
tocomplex(x::AbstractVector) = complex(tonumber(x[1]), tonumber(x[2]))

"Relative difference |a − b| / max(|b|, floor)."
reldiff(a, b; floor=1e-300) = abs(a - b) / max(abs(b), floor)

"""
    read_csv(path) -> (header::Vector{String}, columns::Dict{String,Vector{Float64}})

A plain comma-separated file with one header line; '#' lines are skipped.
"""
function read_csv(path)
    lines = filter(l -> !isempty(strip(l)) && !startswith(strip(l), "#"), readlines(path))
    header = String.(strip.(split(lines[1], ',')))
    cols = Dict(h => Float64[] for h in header)
    for l in lines[2:end]
        f = strip.(split(l, ','))
        length(f) == length(header) || error("$path: a line has $(length(f)) fields, the header $(length(header))")
        for (h, v) in zip(header, f)
            push!(cols[h], lowercase(v) in ("true", "false") ? Float64(v == "true") : parse(Float64, v))
        end
    end
    return header, cols
end

"""
    run_julia(r, env, script, args; timeout, log) -> Bool

Run `julia --project=env script args...` in the working folder with a wall
time limit (seconds); stdout and stderr go to `log`. Returns whether it
exited with code 0 within the limit.
"""
function run_julia(r::Report, env, script, args; timeout=600, log=joinpath(r.work, "grade_run.log"))
    cmd = Cmd(`$(Base.julia_cmd()) --project=$env $script $args`; dir=r.work)
    p = run(pipeline(cmd; stdout=log, stderr=log); wait=false)
    t0 = time()
    while process_running(p)
        if time() - t0 > timeout
            kill(p)
            sleep(1)
            process_running(p) && kill(p, Base.SIGKILL)
            return false
        end
        sleep(0.5)
    end
    return success(p)
end

"""
    binned_mean_error(x; nbins=20) -> (mean, error)

Mean and the error from `nbins` equal blocks (the blocks must be longer than
the autocorrelation time).
"""
function binned_mean_error(x; nbins=20)
    n = length(x) ÷ nbins
    n ≥ 1 || error("too few samples for $nbins bins")
    b = [sum(@view x[(i-1)*n+1:i*n]) / n for i in 1:nbins]
    m = sum(b) / nbins
    return m, sqrt(sum(abs2, b .- m) / (nbins * (nbins - 1)))
end

end
