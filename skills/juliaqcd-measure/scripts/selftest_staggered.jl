# Self-test of check_staggered.jl: the unbroken run must pass every check,
# and each deliberately broken variant must fail the checks named next to it.
#
#   julia --project=ENV selftest_staggered.jl [colors=3 lattice=4,4,4,6]
#
# Runs check_staggered.jl four times in subprocesses; about 6 minutes for
# 4x4x4x6 SU(3) on one core.

const CHECK = joinpath(@__DIR__, "check_staggered.jl")

const CASES = [
    ("none", String[]),
    # η₄ without x₃: the operator stays ε-Hermitian, m + anti-Hermitian, and
    # gauge covariant (the sign is a fixed field), so only the reference, the
    # free spectrum, and the correlators see it.
    ("eta_x3", ["D χ and D† χ equal the reference", "free field: spectrum",
        "matrix of D and all eigenvalues", "M1–M8 × 3 momenta", "free field: M1–M8"]),
    # Mass 2m: the Hermitian part of D is 2m.
    ("mass_factor2", ["D χ and D† χ equal the reference", "D = m + D_KS",
        "free field: spectrum", "matrix of D and all eigenvalues", "Arpack sigma=0",
        "M1–M8 × 3 momenta", "free field: M1–M8", "condensate = reference"]),
    # Periodic time: invisible to ε-hermiticity and gauge covariance;
    # QCDMeasurements stops when asked for these phases.
    ("bc_periodic", ["staggered field round trip", "D χ and D† χ equal the reference",
        "free field: spectrum", "matrix of D and all eigenvalues", "M1–M8 × 3 momenta",
        "free field: M1–M8"]),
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
            println(good ? "CAUGHT  " : "MISSED  ", rpad(mutation, 13), " failed: ",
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
