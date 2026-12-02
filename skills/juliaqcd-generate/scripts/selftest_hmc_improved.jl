# Self-test of check_hmc_improved.jl: the unbroken run must pass every check,
# and each deliberately broken variant must fail the checks named next to it.
# Every broken action must also fail the statistical comparison with the
# reference Metropolis, not only the exact action-value check, to show that
# the comparison has the power to see a wrong action; its line is printed
# for each case.
#
#   julia --project=ENV selftest_hmc_improved.jl [action=iwasaki colors=3 lattice=4,4,4,4]
#
# Runs check_hmc_improved.jl six times in subprocesses, sharing one workdir
# so that the reference Metropolis runs once; about 13 minutes for 4^4 SU(3)
# on one core. Run it on a workstation or cluster node, not on a laptop.

const CHECK = joinpath(@__DIR__, "check_hmc_improved.jl")
const KNOWN = "<P>, <R> of HMC = plain-array Metropolis"

const CASES = [
    ("none", String[]),
    ("one_orientation", ["action value", KNOWN]),
    ("c0_one", ["action value", KNOWN]),
    ("c1_sign", ["action value", KNOWN]),
    ("c1_half", ["action value", KNOWN]),
    # The action is right and <exp(-ΔH)> stays at 1; only the known value sees
    # that the chain samples β/2.
    ("sigma_only", [KNOWN]),
]

function run_case(mutation, extra, workdir)
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) $CHECK mutation=$mutation workdir=$workdir $extra`
    out = read(ignorestatus(cmd), String)
    failed = [strip(split(l, "FAIL"; limit=2)[2]) for l in split(out, '\n') if occursin(r"^\s+FAIL", l)]
    known = something(findfirst(l -> occursin(KNOWN, l), split(out, '\n')), 0)
    return out, failed, known == 0 ? "" : strip(split(out, '\n')[known])
end

function main(args)
    any(startswith("workdir="), args) && error("the self-test chooses its own workdir")
    workdir = mktempdir()
    ok = true
    for (mutation, must_fail) in CASES
        out, failed, known = run_case(mutation, args, workdir)
        if mutation == "none"
            good = isempty(failed) && occursin("ALL PASS", out)
            println(good ? "PASS    " : "BROKEN  ", "unbroken run passes every check")
            good || print(out)
        else
            missing = [name for name in must_fail if !any(f -> startswith(f, name), failed)]
            good = isempty(missing)
            println(good ? "CAUGHT  " : "MISSED  ", rpad(mutation, 16), " failed: ",
                join((first(split(f, "  ")) for f in failed), "; "))
            good || println("        expected failures not seen: ", join(missing, ", "))
        end
        println("        ", known)
        ok &= good
    end
    println(ok ? "SELFTEST PASS" : "SELFTEST FAIL")
    return ok
end

exit(main(ARGS) ? 0 : 1)
