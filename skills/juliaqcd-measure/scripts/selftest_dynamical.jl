# Self-test of check_dynamical.jl: the unbroken run must pass every check,
# and each deliberately broken variant must fail the checks named next to it.
#
#   julia --project=ENV selftest_dynamical.jl [colors=3 lattice=4,4,4,4]
#
# Runs check_dynamical.jl three times in subprocesses, in one work folder, so
# the two ensembles are generated once; about 5 minutes for SU(3) 4⁴ on one
# core.

const CHECK = joinpath(@__DIR__, "check_dynamical.jl")

const CASES = [
    ("none", String[]),
    # Measuring on the thin links of a stout ensemble: the operator is a
    # valid clover operator with the right κ and c_SW, so only a comparison
    # with the generation (or with the reference on smeared links) sees it.
    # The plain Wilson ensemble has no smearing and must still pass.
    ("no_smearing", ["clover + stout: valence links = sea links",
        "clover + stout: measurement D ψ = generation D ψ",
        "clover + stout: valence links = reference stout",
        "clover + stout: 16 channels", "clover + stout: measure_mesons.jl = reference",
        "clover + stout: measure_mesons.jl says unitary point"]),
    # A valence κ other than the sea κ (partially quenched without saying so).
    ("kappa_valence", ["Wilson: measurement D ψ = generation D ψ", "Wilson: 16 channels",
        "clover + stout: measurement D ψ = generation D ψ",
        "clover + stout: measure_mesons.jl = reference",
        "clover + stout: measure_mesons.jl says unitary point"]),
]

function run_case(mutation, extra)
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) $CHECK mutation=$mutation $extra`
    out = read(ignorestatus(cmd), String)
    failed = [strip(split(l, "FAIL"; limit=2)[2]) for l in split(out, '\n') if occursin(r"^\s+FAIL", l)]
    return out, failed
end

function main(args)
    args = any(startswith("workdir="), args) ? args : [args; "workdir=" * mktempdir()]
    ok = true
    for (mutation, must_fail) in CASES
        out, failed = run_case(mutation, args)
        if mutation == "none"
            good = isempty(failed) && occursin("ALL PASS", out)
            println(good ? "PASS    " : "BROKEN  ", "unbroken run passes every check")
            good || print(out)
        else
            missing = [name for name in must_fail if !any(f -> startswith(f, name), failed)]
            # the plain Wilson ensemble has no smearing to forget
            extra = mutation == "no_smearing" ? [f for f in failed if startswith(f, "Wilson:")] : String[]
            good = isempty(missing) && isempty(extra)
            println(good ? "CAUGHT  " : "MISSED  ", rpad(mutation, 14), " failed: ",
                join((first(split(f, "  ")) for f in failed), "; "))
            isempty(missing) || println("        expected failures not seen: ", join(missing, ", "))
            isempty(extra) || println("        unexpected failures: ", join(extra, ", "))
            good || print(out)
        end
        flush(stdout)
        ok &= good
    end
    println(ok ? "SELFTEST PASS" : "SELFTEST FAIL")
    return ok
end

exit(main(ARGS) ? 0 : 1)
