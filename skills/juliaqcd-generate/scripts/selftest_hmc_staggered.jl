# Shows that check_hmc_staggered.jl catches deliberately broken staggered
# HMC. Runs the check once correct and once per broken variant, for nf = 4
# and for nf = 2 (RHMC), and passes when every correct run passes and every
# broken run fails the check named for it.
#
#   julia --project=ENV selftest_hmc_staggered.jl
#
# 4^4 SU(3), mass 0.1; five runs, about 16 minutes on one core.

const CHECK = joinpath(@__DIR__, "check_hmc_staggered.jl")
const BASE = ["colors=3", "lattice=4,4,4,4", "mass=0.1", "ntraj=40", "therm=10"]

# (nf, mutation) => the checks that must fail
const CASES = [
    (4, "none", String[]),
    (4, "force_mass", ["force = finite difference", "rms ΔH ∝ δτ²"]),
    (4, "phi_full", ["heat bath φ", "<S_F> after the heat bath"]),
    (2, "none", String[]),
    (2, "force_nf", ["force = finite difference", "rms ΔH ∝ δτ²"]),
]

function run_case(nf, mutation)
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) $CHECK $BASE nf=$nf mutation=$mutation`
    text = read(pipeline(ignorestatus(cmd); stderr=stdout), String)
    failed = [strip(split(l, "FAIL"; limit=2)[2]) for l in split(text, '\n') if occursin(r"^\s+FAIL", l)]
    return occursin("ALL PASS", text), failed, text
end

function main()
    allok = true
    for (nf, mutation, must_fail) in CASES
        ok, failed, text = run_case(nf, mutation)
        if mutation == "none"
            good = ok && isempty(failed)
            println(good ? "PASS    " : "BROKEN  ", "nf=$nf correct code passes every check")
        else
            missing = [name for name in must_fail if !any(f -> startswith(f, name), failed)]
            good = !ok && isempty(missing)
            println(good ? "CAUGHT  " : "MISSED  ", "nf=$nf ", rpad(mutation, 11), " failed: ",
                join((first(split(f, "  ")) for f in failed), "; "))
            isempty(missing) || println("        expected failures not seen: ", join(missing, ", "))
        end
        good || println(text)
        flush(stdout)
        allok &= good
    end
    println(allok ? "SELFTEST PASS" : "SELFTEST FAIL")
    return allok
end

exit(main() ? 0 : 1)
