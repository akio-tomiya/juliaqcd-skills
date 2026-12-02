# Machine-readable results for the check scripts (check_hmc.jl,
# check_hmc_wilson.jl, check_measure.jl, check_fermion.jl, check_area_law.jl,
# check_group.jl). Each script records every check here; with `json=<path>`
# on its command line it also writes them to a JSON file:
#
#   {"script": "check_hmc", "arguments": ["colors=3", "lattice=4,4,4,4"],
#    "pass": true, "error": null, "seconds": 95.2, "julia": "1.11.9",
#    "packages": {"Gaugefields": "1.1.16", ...},
#    "checks": [{"name": "reversibility", "pass": true,
#                "detail": "max|ΔU| = 3.1e-15, ...",
#                "values": {"max_dU": 3.1e-15, "tolerance_dU": 1e-10, ...}}, ...]}
#
# `values` holds the numbers behind each decision (measured value, error,
# reference, tolerance) as the script gives them. A script that stops with an
# error still writes the file, with "pass": false and the message in "error",
# and the checks recorded before the error. NaN and ±Inf are written as
# null. Julia standard library only.

module CheckReport

export record_check!, run_with_report

const CHECKS = Any[]

"""
    record_check!(name, ok, detail; values...)

Record one check. `values` are the numbers behind the decision, for example
`slope=2.01, low=1.8, high=2.2`.
"""
function record_check!(name, ok::Bool, detail; values...)
    push!(CHECKS, (name=String(name), pass=ok, detail=String(detail),
        values=Dict{String,Any}(String(k) => v for (k, v) in values)))
    return ok
end

"Path given by `json=<path>` among the arguments, or `nothing`."
function report_path(args)
    i = findlast(a -> startswith(a, "json="), args)
    return i === nothing ? nothing : String(split(args[i], '='; limit=2)[2])
end

"""
    run_with_report(main, args, script)

Call `main(args)`. With `json=<path>` among the arguments, write the
recorded checks to that file afterwards, also when `main` throws.
"""
function run_with_report(main, args, script)
    path = report_path(args)
    path === nothing && return main(args)
    t0 = time()
    try
        ok = main(args)
        write_report(path; script, args, pass=ok, error=nothing, seconds=time() - t0)
        return ok
    catch e
        write_report(path; script, args, pass=false, error=sprint(showerror, e), seconds=time() - t0)
        rethrow()
    end
end

const PACKAGES = ("Gaugefields", "LatticeDiracOperators", "QCDMeasurements",
    "LatticeMatrices", "Wilsonloop", "JACC", "LatticeQCD")

function package_versions()
    d = Dict{String,Any}()
    for (id, m) in Base.loaded_modules
        id.name in PACKAGES || continue
        v = pkgversion(m)
        d[id.name] = v === nothing ? nothing : string(v)
    end
    return d
end

function write_report(path; script, args, pass, error, seconds)
    report = Dict{String,Any}(
        "script" => script, "arguments" => collect(String, args), "pass" => pass,
        "error" => error, "seconds" => round(seconds; digits=1),
        "julia" => string(VERSION), "packages" => package_versions(),
        "checks" => [Dict{String,Any}("name" => c.name, "pass" => c.pass,
            "detail" => c.detail, "values" => c.values) for c in CHECKS])
    dir = dirname(path)
    isempty(dir) || mkpath(dir)
    open(path, "w") do io
        json(io, report)
        println(io)
    end
    return path
end

# A minimal JSON writer, with Dict keys in sorted order.
json(io, x::AbstractString) = escape_json(io, x)
json(io, x::Symbol) = escape_json(io, String(x))
json(io, x::Bool) = print(io, x ? "true" : "false")
json(io, ::Nothing) = print(io, "null")
json(io, x::Integer) = print(io, x)
json(io, x::Real) = isfinite(x) ? print(io, repr(Float64(x))) : print(io, "null")
json(io, x::Union{AbstractVector,Tuple}) = (print(io, "["); join_items(io, x, json); print(io, "]"))
json(io, x::NamedTuple) = json(io, Dict(String(k) => v for (k, v) in pairs(x)))
function json(io, x::AbstractDict)
    print(io, "{")
    join_items(io, sort(collect(keys(x)); by=string), k -> (escape_json(io, string(k)); print(io, ": "); json(io, x[k])))
    print(io, "}")
end
json(io, x) = escape_json(io, string(x))
json(x) = sprint(json, x)

function join_items(io, items, f)
    first = true
    for item in items
        first || print(io, ", ")
        first = false
        f === json ? json(io, item) : f(item)
    end
end

function escape_json(io, s::AbstractString)
    print(io, '"')
    for c in s
        if c == '"'
            print(io, "\\\"")
        elseif c == '\\'
            print(io, "\\\\")
        elseif c == '\n'
            print(io, "\\n")
        elseif c == '\t'
            print(io, "\\t")
        elseif c < ' '
            print(io, "\\u", string(UInt32(c); base=16, pad=4))
        else
            print(io, c)
        end
    end
    print(io, '"')
end

end # module
