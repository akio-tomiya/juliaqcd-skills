# Self-test of check_eigen.jl: the unbroken run must pass every check, and
# each deliberately broken variant must fail the checks named next to it.
#
#   julia --project=ENV selftest_eigen.jl [colors=3 lattice=2,2,2,4]
#
# Runs check_eigen.jl four times in subprocesses; about 2 minutes for
# 2x2x2x4 SU(3) on one core.

const CHECK = joinpath(@__DIR__, "check_eigen.jl")

const CASES = [
    ("none", String[]),
    # κ off by 2%: the spectrum stays closed under λ → λ* and gauge
    # invariant, so only the reference and the free formula see it.
    ("kappa_convention", ["Wilson: matrix of D equals the reference",
        "Wilson: all", "Wilson–clover: all", "Wilson: Arpack sigma=0",
        "free field, Wilson: spectrum = formula",
        "EigenvalueMeasurement, older field: Arpack :SM"]),
    # Periodic time: again invisible to γ5-hermiticity and gauge invariance.
    ("bc_periodic", ["Wilson: matrix of D equals the reference", "Wilson: all",
        "free field, Wilson: spectrum = formula",
        "EigenvalueMeasurement, older field: Arpack :SM"]),
    # A clover coefficient other than the one asked for (the value the
    # constructor of EigenvalueMeasurement fixes): only the clover reference
    # sees it; the free field cannot, its clover term is zero.
    ("csw_default", ["Wilson–clover: matrix of D equals the reference",
        "Wilson–clover: all", "Wilson–clover: Arpack sigma=0"]),
]

function run_case(mutation, extra)
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) $CHECK mutation=$mutation $extra`
    out = read(ignorestatus(cmd), String)
    failed = [strip(split(l, "FAIL"; limit=2)[2]) for l in split(out, '\n') if occursin(r"^\s+FAIL", l)]
    return out, failed
end

function main(args)
    ok = true
    for (mutation, must_fail) in CASES
        out, failed = run_case(mutation, args)
        if mutation == "none"
            good = isempty(failed) && occursin("ALL PASS", out)
            println(good ? "PASS    " : "BROKEN  ", "unbroken run passes every check")
            good || print(out)
        else
            missing = [name for name in must_fail if !any(f -> startswith(f, name), failed)]
            good = isempty(missing)
            println(good ? "CAUGHT  " : "MISSED  ", rpad(mutation, 17), " failed: ",
                join((first(split(f, "  ")) for f in failed), "; "))
            good || (println("        expected failures not seen: ", join(missing, ", ")); print(out))
        end
        flush(stdout)
        ok &= good
    end
    println(ok ? "SELFTEST PASS" : "SELFTEST FAIL")
    return ok
end

exit(main(ARGS) ? 0 : 1)
