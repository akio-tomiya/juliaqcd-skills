# Checks the eigenvalues of the Wilson and Wilson–clover Dirac operators of
# JuliaQCD on a small lattice: the route this skill uses (`dirac_matrix` of
# fermion_common.jl, then a dense diagonalization or Arpack), QCDMeasurements'
# `EigenvalueMeasurement`, and LatticeDiracOperators' `eigensystem`
# (Sakurai–Sugiura). Each check prints PASS or FAIL; exit code 1 on any FAIL.
# json=<path> also writes every check, with its numbers, to a JSON file
# (CheckReport.jl in juliaqcd-extend).
#
#   julia --project=ENV check_eigen.jl colors=3 lattice=2,2,2,4
#
# Optional: kappa=0.12, csw=1.5, nev=10, seed=2024, workdir=<tmp dir>,
# mutation=<name> (deliberately broken variants for selftest_eigen.jl).
# Four dimensions only. Staggered fermions are not covered here.
#
# Cost on one core for SU(3): 2x2x2x4 (dimension 384) about 30 seconds and
# 1.4 GB once the environment is compiled; 4x4x4x4 (dimension 3072) about
# 6 minutes and 2.9 GB, mostly eleven dense diagonalizations of 3072 × 3072
# matrices.
#
# The oracle is FermionReference.jl (plain arrays, Julia standard library):
# its `dense_matrix` of `apply_dirac` on the same links, diagonalized with
# `eigvals`. Checks (rough field unless stated):
#  1. Wilson and clover: every entry of `dirac_matrix` equals the reference
#     matrix (ordering, κ, c_SW, boundary phases)
#  2. Wilson and clover: all eigenvalues equal the reference
#  3. Wilson and clover: Arpack `eigs(…; sigma=0)` (shift-invert) on
#     `dirac_matrix` gives the nev eigenvalues of smallest |λ| of the reference
#  4. γ5-hermiticity: γ5 D γ5 = D†, and the spectrum is closed under λ → λ*
#  5. gauge invariance: the spectrum after a random gauge transformation
#  6. free field: the spectrum equals 1 − 2κ Σ cos p ± 2iκ (Σ sin² p)^{1/2}
#     (Wilson, and clover, whose term vanishes on unit links)
#  7. EigenvalueMeasurement on the fields of `gauge_configuration`: stops with
#     an error in QCDMeasurements 1.0.2 (LatticeDiracOperators 1.1.6 to
#     1.1.8); if a later version works, its values must equal the reference
#  8. EigenvalueMeasurement, Wilson, on a copy of the links in the older field
#     type (`Initialize_Gaugefields(N, 0, L...)`): Arpack (which=:SM) stops,
#     or gives eigenvalues of D; whether they are the nev smallest |λ| is
#     printed, not required (on 4⁴ rough fields they often are not, and
#     Arpack sometimes stops at its iteration limit)
#  9. the same with solver="exact": the nev eigenvalues of smallest real part,
#     whatever `which` says
# 10. the same with BoundaryCondition=[1,1,1,1]: the periodic spectrum
# 11. EigenvalueMeasurement with fermiontype="WilsonClover": stops in both
#     field types, or equals the reference
# 12. eigensystem (Sakurai–Sugiura) on the Wilson operator, both field types:
#     stops with an error, or finds every eigenvalue inside the contour

import JACC
JACC.@init_backend
using Gaugefields
using Printf
using Random
include(joinpath(@__DIR__, "measure_common.jl"))
include(joinpath(@__DIR__, "fermion_common.jl"))
include(joinpath(@__DIR__, "LatticeReference.jl"))
import .LatticeReference as LR
include(joinpath(@__DIR__, "FermionReference.jl"))
import .FermionReference as FR
include(joinpath(@__DIR__, "..", "..", "juliaqcd-extend", "scripts", "GaugeGroups.jl"))
using .GaugeGroups
include(joinpath(@__DIR__, "..", "..", "juliaqcd-extend", "scripts", "CheckReport.jl"))
using .CheckReport

const RESULTS = Tuple{String,Bool,String}[]

# Deliberately broken variants, used only by selftest_eigen.jl:
#   kappa_convention  JuliaQCD gets κ' = 1/(m₀ + 8) with m₀ = 1/(2κ) − 4,
#                     the factor 2 of κ = 1/(2m₀ + 8) dropped (κ' ≈ 1.02 κ)
#   bc_periodic       JuliaQCD with periodic instead of antiperiodic time
#   csw_default       JuliaQCD clover with c_SW = 1.5612 instead of the value
#                     asked for
const MUTATION = Ref("none")

function record(name, ok, detail; values...)
    push!(RESULTS, (name, ok, detail))
    record_check!(name, ok, detail; values...)
    println("  ", ok ? "PASS" : "FAIL", "  ", rpad(name, 60), detail)
    flush(stdout)
end

jq_κ(κ) = MUTATION[] == "kappa_convention" ? 1 / ((1 / (2κ) - 4) + 8) : κ
jq_bc(bc) = MUTATION[] == "bc_periodic" ? (bc[1], bc[2], bc[3], 1) : bc
jq_csw(c) = MUTATION[] == "csw_default" && c != 0 ? 1.5612 : c

"JuliaQCD's matrix of D on the v1 field `U`, through the variant under test."
jq_matrix(U; κ, cSW=0.0, bc) = dirac_matrix(U; κ=jq_κ(κ), cSW=jq_csw(cSW), bc=jq_bc(bc))

"Rough field: each link exp(s X) with X a Gaussian element of the algebra."
function rough_field(rng, G, L; s=0.6)
    gens = generators(G)
    return [[exp(s * sum(randn(rng) * Ta for Ta in gens)) for _ in CartesianIndices(L)] for _ in 1:4]
end

"The reference matrix of D on the links `F`."
function reference_matrix(F, n, L; κ, cSW=0.0, bc)
    Fcl = cSW == 0 ? nothing : FR.clover_fields(F)
    return FR.dense_matrix(v -> FR.apply_dirac(F, v; κ, cSW, bc, F=Fcl), (n, 4, L...))
end

"Greatest distance from each target eigenvalue to its nearest unused computed one."
function match_spectra(computed, target)
    length(computed) >= length(target) || return Inf
    used = falses(length(computed))
    worst = 0.0
    for λ in target
        d, j = findmin(k -> used[k] ? Inf : abs(computed[k] - λ), eachindex(computed))
        used[j] = true
        worst = max(worst, d)
    end
    return worst
end

"""
Compare `nev` computed low modes with the reference spectrum: each must be a
reference eigenvalue, and their |λ| must be the nev smallest |λ| (ties between
λ and λ* make the set ambiguous, the magnitudes are not).
"""
function compare_low_modes(vals, λref, nev)
    length(vals) >= nev || return (Inf, Inf)
    d = match_spectra(λref, vals)
    m = maximum(abs.(sort(abs.(vals))[1:nev] .- sort(abs.(λref))[1:nev]))
    return (d, m)
end

"Copy of the links `F` in the older field type of Gaugefields (no MPILattice backend)."
function legacy_field(F, n, L)
    Ul = Initialize_Gaugefields(n, 0, L...; condition="cold")
    for μ in 1:4, x in CartesianIndices(L), a in 1:n, b in 1:n
        Ul[μ][a, b, Tuple(x)...] = F[μ][x][a, b]
    end
    set_wing_U!(Ul)
    return Ul
end

"First line of an error message, shortened."
function errline(e)
    lines = filter(!isempty, strip.(split(sprint(showerror, e), '\n')))
    t = string(nameof(typeof(e)))
    s = isempty(lines) ? t : startswith(first(lines), t) ? first(lines) : t * ": " * first(lines)
    return String(s[1:min(end, 110)])
end

"`EigenvalueMeasurement` values, or the error message if it throws."
function try_eigen(U; kw...)
    try
        m = EigenvalueMeasurement(U; verbose_level=0, kw...)
        vals = redirect_stdout(devnull) do
            get_value(measure(m, U))[1]
        end
        return vals, ""
    catch e
        return nothing, errline(e)
    end
end

function main(args)
    a = parse_args(args)
    check_keys(a, ("colors", "csw", "json", "kappa", "lattice", "mutation", "nev", "seed", "workdir"))
    N = getarg(a, "colors", 3)
    L = getarg(a, "lattice", (2, 2, 2, 4))
    κ = getarg(a, "kappa", 0.12)
    cSW = getarg(a, "csw", 1.5)
    nev = getarg(a, "nev", 10)
    seed = getarg(a, "seed", 2024)
    workdir = mkpath(getarg(a, "workdir", mktempdir()))
    MUTATION[] = getarg(a, "mutation", "none")
    MUTATION[] == "none" || println("!! mutation = ", MUTATION[], " (deliberately broken)")
    length(L) == 4 || error("four dimensions only")
    bc = (1, 1, 1, -1)
    G = SU(N)
    rng = Xoshiro(seed)
    tol = 1e-10
    n = 4N * prod(L)
    t_start = time()
    println("== check_eigen: SU($N), lattice ", join(L, "x"), " (dimension $n), κ = $κ, c_SW = $cSW, ",
        "nev = $nev, boundary phases $bc")

    F = rough_field(rng, G, L)
    U = gauge_configuration(L; colors=N, start=:cold, process_grid=(1, 1, 1, 1))
    set_links!(U, LR.to_host(F), joinpath(workdir, "rough.jld2"))
    ops = (("Wilson", 0.0), ("Wilson–clover", cSW))
    Mref = Dict(name => reference_matrix(F, N, L; κ, cSW=c, bc) for (name, c) in ops)
    λref = Dict(name => eigvals(M) for (name, M) in Mref)
    tbuild = Dict{String,Float64}()
    Ds = Dict{String,SparseMatrixCSC{ComplexF64,Int}}()
    for (name, c) in ops
        tbuild[name] = @elapsed Ds[name] = jq_matrix(U; κ, cSW=c, bc)
    end
    λjq = Dict(name => eigvals(Matrix(D)) for (name, D) in Ds)

    # 1, 2, 3. the route of this skill against the reference
    for (name, _) in ops
        e = maximum(abs.(Matrix(Ds[name]) .- Mref[name]))
        record("$name: matrix of D equals the reference", e <= 1e-13,
            @sprintf("max |ΔD_ij| = %.1e (%d nonzeros, built in %.1f s)", e, nnz(Ds[name]), tbuild[name]);
            max_difference=e, tolerance=1e-13, nonzeros=nnz(Ds[name]), seconds=tbuild[name])
    end
    for (name, _) in ops
        d = match_spectra(λjq[name], λref[name])
        record("$name: all $n eigenvalues equal the reference", d <= tol,
            @sprintf("max distance %.1e; smallest |λ| %.4f", d, minimum(abs, λref[name]));
            max_distance=d, tolerance=tol, dimension=n)
    end
    for (name, _) in ops
        t0 = time()
        vals = QCDMeasurements.Arpack.eigs(Ds[name]; nev, sigma=0.0)[1]
        d, m = compare_low_modes(vals, λref[name], nev)
        record("$name: Arpack sigma=0 = the $nev smallest |λ|", d <= tol && m <= tol,
            @sprintf("distance %.1e, |λ| %.1e; |λ| from %.4f to %.4f; %.1f s", d, m,
                minimum(abs, vals), maximum(abs, vals), time() - t0);
            max_distance=d, max_abs_difference=m, tolerance=tol, nev=nev)
    end

    # 4. γ5-hermiticity
    G5 = kron(Matrix{ComplexF64}(I, prod(L), prod(L)), kron(FR.GAMMA5, Matrix{ComplexF64}(I, N, N)))
    for (name, _) in ops
        M = Matrix(Ds[name])
        h = maximum(abs.(G5 * M * G5 .- M'))
        c = match_spectra(λjq[name], conj.(λjq[name]))
        record("$name: γ5 D γ5 = D†, spectrum closed under λ → λ*", h <= 1e-13 && c <= tol,
            @sprintf("max |γ5Dγ5 − D†| = %.1e, max distance λ* to λ %.1e", h, c);
            gamma5_hermiticity=h, conjugation=c, tolerance=tol)
    end

    # 5. gauge invariance
    g = [random_element(rng, G) for _ in CartesianIndices(L)]
    Ug = gauge_configuration(L; colors=N, start=:cold, process_grid=(1, 1, 1, 1))
    set_links!(Ug, LR.to_host(LR.gauge_transform(F, g)), joinpath(workdir, "gauge.jld2"))
    for (name, c) in ops
        λg = eigvals(Matrix(jq_matrix(Ug; κ, cSW=c, bc)))
        d = match_spectra(λg, λjq[name])
        record("$name: spectrum gauge invariant", d <= tol, @sprintf("max distance %.1e", d);
            max_distance=d, tolerance=tol)
    end

    # 6. free field
    U0 = gauge_configuration(L; colors=N, start=:cold, process_grid=(1, 1, 1, 1))
    λfree = FR.free_spectrum(L, κ; bc, n=N)
    for (name, c) in ops
        λ0 = eigvals(Matrix(jq_matrix(U0; κ, cSW=c, bc)))
        d = match_spectra(λ0, λfree)
        record("free field, $name: spectrum = formula", d <= tol, @sprintf("max distance %.1e", d);
            max_distance=d, tolerance=tol)
    end

    # 7. EigenvalueMeasurement on the v1 field
    vals, err = try_eigen(U; fermiontype="Wilson", κ=jq_κ(κ), nev, which=:SM,
        BoundaryCondition=collect(jq_bc(bc)))
    if vals === nothing
        record("EigenvalueMeasurement, v1 field: stops (known)", true, "error: " * err;
            stops=true, error=err)
    else
        d, m = compare_low_modes(vals, λref["Wilson"], nev)
        record("EigenvalueMeasurement, v1 field: works, = reference", d <= tol && m <= tol,
            @sprintf("distance %.1e, |λ| %.1e", d, m); stops=false, max_distance=d, max_abs_difference=m, tolerance=tol)
    end

    # 8, 9, 10. EigenvalueMeasurement on the older field type
    Ul = legacy_field(F, N, L)
    t0 = time()
    vals, err = try_eigen(Ul; fermiontype="Wilson", κ=jq_κ(κ), nev, which=:SM,
        BoundaryCondition=collect(jq_bc(bc)))
    if vals === nothing
        # Arpack in regular mode can stop at its iteration limit (seen on 4⁴)
        record("EigenvalueMeasurement, older field: Arpack :SM", true, "stops: " * err; stops=true, error=err)
    else
        d, m = compare_low_modes(vals, λref["Wilson"], nev)
        record("EigenvalueMeasurement, older field: Arpack :SM", d <= tol,
            @sprintf("eigenvalues of D to %.1e; the %d smallest |λ|: %s (|λ| off by %.1e); %.1f s",
                d, nev, m <= tol ? "yes" : "NO", m, time() - t0);
            max_distance=d, tolerance=tol, smallest_magnitudes=m <= tol, max_abs_difference=m)
    end
    vals, err = try_eigen(Ul; fermiontype="Wilson", κ=jq_κ(κ), nev, which=:SM, solver="exact",
        BoundaryCondition=collect(jq_bc(bc)))
    if vals === nothing
        record("EigenvalueMeasurement, exact: smallest Re λ", false, "error: " * err; error=err)
    else
        byre = sort(λref["Wilson"]; by=z -> (real(z), imag(z)))[1:nev]
        d = match_spectra(vals, byre)
        same_as_SM = compare_low_modes(vals, λref["Wilson"], nev)[2] <= tol
        record("EigenvalueMeasurement, exact: smallest Re λ", d <= tol,
            @sprintf("distance to the %d smallest Re λ %.1e; equal to the %d smallest |λ|: %s",
                nev, d, nev, same_as_SM ? "yes" : "no");
            max_distance=d, tolerance=tol, equal_to_smallest_magnitude=same_as_SM)
    end
    bcp = (1, 1, 1, 1)
    vals, err = try_eigen(Ul; fermiontype="Wilson", κ=jq_κ(κ), nev=n, solver="exact",
        BoundaryCondition=collect(jq_bc(bcp)))
    if vals === nothing
        record("EigenvalueMeasurement, BoundaryCondition periodic", false, "error: " * err; error=err)
    else
        d = match_spectra(vals, eigvals(reference_matrix(F, N, L; κ, bc=bcp)))
        record("EigenvalueMeasurement, BoundaryCondition periodic", d <= tol,
            @sprintf("all %d eigenvalues, max distance %.1e", n, d); max_distance=d, tolerance=tol)
    end

    # 11. EigenvalueMeasurement for clover
    out = String[]
    ok = true
    vals_c = nothing
    for (tag, field) in (("v1", U), ("older", Ul))
        vals, err = try_eigen(field; fermiontype="WilsonClover", κ=jq_κ(κ), nev=n, solver="exact")
        if vals === nothing
            push!(out, "$tag: " * err[1:min(end, 60)])
        else
            d = match_spectra(vals, λref["Wilson–clover"])
            ok &= d <= tol
            push!(out, @sprintf("%s: works, distance %.1e (no cSW keyword)", tag, d))
        end
    end
    record("EigenvalueMeasurement, WilsonClover: stops or = ref", ok, join(out, "; "); details=out)

    # 12. eigensystem
    origin = 0.5 + 0im
    dist = sort(abs.(λref["Wilson"] .- origin))
    k = min(12, n - 1)
    radius = sqrt(dist[k] * dist[k+1])
    inside = count(z -> abs(z - origin) < radius, λref["Wilson"])
    x1 = fermion_field(U; bc=jq_bc(bc))
    D1 = Dirac_operator(U, x1, dirac_parameters(; κ=jq_κ(κ), bc=jq_bc(bc)))(U)
    xl = Initialize_pseudofermion_fields(Ul[1], "Wilson"; nowing=true)
    Dl = Dirac_operator(Ul, xl, Dict{String,Any}("Dirac_operator" => "Wilson", "κ" => jq_κ(κ), "r" => 1.0,
        "eps_CG" => 1e-14, "MaxCGstep" => 3000, "verbose_level" => 0))(Ul)
    nl = length(xl)
    fill1!(y, f) = (for i in 1:nl; y[i] = f(); end; set_wing_fermion!(y); y)
    rand_v1(f) = y -> set_fermion!(y, reshape([f() for _ in 1:n], N, 4, L...))
    for (tag, D, x, z2!, gauss!) in (
        ("v1", D1, x1, rand_v1(() -> rand(rng, (-1.0, 1.0)) + 0im), rand_v1(() -> randn(rng, ComplexF64))),
        ("older", Dl, xl, y -> fill1!(y, () -> rand(rng, (-1.0, 1.0)) + 0im), y -> fill1!(y, () -> randn(rng, ComplexF64))))
        t0 = time()
        res = try
            redirect_stdout(devnull) do
                eigensystem(D, x, radius, origin, z2!, gauss!; L0=8, Nq=64, M=8, κ=2, MaxCGstep=3000,
                    epsCG=1e-22, δ=1e-10)
            end
        catch e
            errline(e)
        end
        name = "eigensystem, $tag field: stops or finds all $inside"
        if res isa AbstractString
            record(name, true, "error: " * res; stops=true, error=res, inside=inside)
        else
            found = res[1]
            d = isempty(found) ? 0.0 : match_spectra(λref["Wilson"], found)
            record(name, length(found) == inside && d <= 1e-8,
                @sprintf("found %d of %d, max distance %.1e; %.0f s", length(found), inside, d, time() - t0);
                stops=false, found=length(found), inside=inside, max_distance=d, tolerance=1e-8)
        end
    end

    ok = all(r -> r[2], RESULTS)
    println(@sprintf("%s (%.0f s)", ok ? "ALL PASS" : "SOME CHECKS FAILED", time() - t_start))
    return ok
end

exit(run_with_report(main, ARGS, "check_eigen") ? 0 : 1)
