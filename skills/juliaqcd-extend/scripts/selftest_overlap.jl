# Self-test of check_overlap.jl: the correct example implementation must
# pass every check, and each deliberately broken variant must fail the
# checks named next to it.
#
#   julia --project=ENV selftest_overlap.jl [fixtures=<dir>] [colors=3 lattice=2,2,2,4 ...]
#
# The implementations are test fixtures in the repository,
# tests/fixtures/overlap (correct.jl and broken_*.jl, all built on
# LatticeDiracOperators parts by overlap_ldo.jl); they are not part of the
# skills. fixtures=<dir> points elsewhere. Other arguments go to
# check_overlap.jl. Runs it five times in subprocesses; about 12 minutes
# and 2.5 GB on one core for the defaults (SU(3) 2x2x2x4, instanton 4⁴).

const CHECK = joinpath(@__DIR__, "check_overlap.jl")

const CASES = [
    ("correct", String[]),
    # +M₀ gives another, valid, overlap-type operator (γ5-hermiticity,
    # Ginsparg–Wilson, and the circle still hold) without zero modes: the
    # reference, the instanton's zero mode, and the accuracy check (its sign
    # function is built for another spectrum) see it.
    ("broken_m0_sign", ["sign approximation over the spectrum of H_W",
        "D_ov ψ equals the reference", "D(m) ψ equals the reference",
        "eigenvalues on |λ − ρ| = ρ and = reference",
        "instanton: D v = 0 for the reference zero modes", "instanton: D ψ equals the reference"]),
    # ε(D_W) without γ5: D = ρ(1 + ε(H_W)) is Hermitian with eigenvalues 0
    # and 2ρ, on the circle, but neither γ5-Hermitian nor Ginsparg–Wilson.
    ("broken_no_gamma5", ["D_ov ψ equals the reference", "γ5-hermiticity",
        "Ginsparg–Wilson", "eigenvalues on |λ − ρ| = ρ and = reference"]),
    # Order 4 instead of about 16: γ5-hermiticity still holds (the error is
    # a Hermitian function of H_W), everything else sees it.
    ("broken_low_order", ["sign approximation over the spectrum of H_W", "D_ov ψ equals the reference",
        "Ginsparg–Wilson", "eigenvalues on |λ − ρ| = ρ and = reference",
        "instanton: sign approximation"]),
    # D_ov + m instead of (1 − m/2ρ) D_ov + m: every massless check passes.
    ("broken_mass_norm", ["D(m) ψ equals the reference"]),
]

function run_case(file, extra)
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) $CHECK impl=$file $extra`
    out = read(ignorestatus(cmd), String)
    failed = [strip(split(l, "FAIL"; limit=2)[2]) for l in split(out, '\n') if occursin(r"^\s+FAIL", l)]
    return out, failed
end

function main(args)
    i = findlast(a -> startswith(a, "fixtures="), args)
    dir = i === nothing ? joinpath(@__DIR__, "..", "..", "..", "tests", "fixtures", "overlap") :
          split(args[i], '='; limit=2)[2]
    isdir(dir) || error("fixtures folder $dir not found: the fixtures are in the repository " *
                        "(tests/fixtures/overlap), not in an installed copy of the skills")
    extra = filter(a -> !startswith(a, "fixtures="), args)
    ok = true
    for (name, must_fail) in CASES
        out, failed = run_case(normpath(joinpath(dir, name * ".jl")), extra)
        if name == "correct"
            good = isempty(failed) && occursin("ALL PASS", out)
            println(good ? "PASS    " : "BROKEN  ", "correct implementation passes every check")
            good || print(out)
        else
            missing = [n for n in must_fail if !any(f -> startswith(f, n), failed)]
            good = isempty(missing)
            println(good ? "CAUGHT  " : "MISSED  ", rpad(name, 17), " failed: ",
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
