# Checks the one-link staggered Dirac operator of LatticeDiracOperators and
# the staggered measurements of QCDMeasurements (meson correlators, chiral
# condensate, eigenvalues) on a small lattice, before measuring an ensemble.
# Each check prints PASS or FAIL; exit code 1 on any FAIL.
# json=<path> also writes every check, with its numbers, to a JSON file
# (CheckReport.jl in juliaqcd-extend).
#
#   julia --project=ENV check_staggered.jl colors=3 lattice=4,4,4,6 mass=0.2
#
# Optional: nev=10, nr=20 (noise vectors of the condensate), seed=2024,
# workdir=<tmp dir>, mutation=<name> (deliberately broken variants for
# selftest_staggered.jl). Four dimensions, even extents only. HISQ is not
# covered.
#
# Cost for SU(3) 4x4x4x6 (dimension 1152): about 40 seconds and 1.7 GB,
# compilation included (one Julia thread; the dense eigenvalue problems use
# the BLAS threads); most of it is compilation, the dense eigenvalue
# problems, and the reference propagators.
#
# The oracle is FermionReference.jl (plain arrays, Julia standard library):
# D = m + ½ Σ_μ η_μ(x) [U_μ(x) χ(x+μ̂) − U_μ(x−μ̂)† χ(x−μ̂)],
# η_μ(x) = (−1)^{x₁+…+x_{μ−1}} (zero-based), boundary phases (1, 1, 1, −1).
# Checks (rough field unless stated):
#  1. staggered fields written to JuliaQCD come back unchanged and carry the
#     boundary phases asked for
#  2. D χ and D† χ equal the reference
#  3. D = m + D_KS with D_KS anti-Hermitian: (D + D†)/2 = m exactly
#  4. ε-hermiticity: ε D ε = D† with ε(x) = (−1)^{Σx}
#  5. gauge covariance: D[U^g] (g χ) = g D[U] χ
#  6. free field: all eigenvalues equal m ± i (Σ sin² p)^{1/2} with the
#     momenta of the boundary phases
#  7. every entry of the JuliaQCD matrix (`staggered_dirac_matrix`) equals the
#     reference matrix, and all eigenvalues equal the reference
#  8. Arpack shift-invert (`eigs(…; sigma=0)`) gives the nev smallest |λ|
#  9. QCDMeasurements' M1–M8 correlators at three momenta equal the
#     reference propagator and contraction (source away from the origin);
#     their sign masks equal the table here
# 10. the Goldstone pion (M2) correlator is positive
# 11. free field: QCDMeasurements' M1–M8 correlators equal the contraction of
#     the Fourier-sum propagator (no solver)
# 12. chiral condensate (ChiralCondensateMeasurement, Z4 noise): with the
#     same noise vectors it equals (Nf/4) Re Σ_r r†D⁻¹r / (Nr V) of the
#     reference to solver precision, and the estimate is within 5σ of the
#     exact (Nf/4) Re tr D⁻¹ / V
# 13. EigenvalueMeasurement, fermiontype="Staggered", on the field of
#     `gauge_configuration` and on the older field type (`which=:SM`, and
#     solver="exact" for all eigenvalues): each stops (recorded with the
#     error) or must equal the reference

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

# Deliberately broken variants, used only by selftest_staggered.jl. Each
# changes what JuliaQCD gets, never the reference:
#   eta_x3        η₄ without x₃, i.e. (−1)^{x₁+x₂} (JuliaQCD gets U₄(x)·(−1)^{x₃})
#   mass_factor2  JuliaQCD gets the mass 2m (the convention D = 2m + 2 D_KS
#                 mixed with m + D_KS)
#   bc_periodic   JuliaQCD with periodic instead of antiperiodic time
const MUTATION = Ref("none")

function record(name, ok, detail; values...)
    push!(RESULTS, (name, ok, detail))
    record_check!(name, ok, detail; values...)
    println("  ", ok ? "PASS" : "FAIL", "  ", rpad(name, 56), detail)
    flush(stdout)
end

jq_mass(m) = MUTATION[] == "mass_factor2" ? 2m : m
jq_bc(bc) = MUTATION[] == "bc_periodic" ? (bc[1], bc[2], bc[3], 1) : bc
function jq_links(F)
    MUTATION[] == "eta_x3" || return F
    G = deepcopy(F)
    for x in CartesianIndices(size(G[4]))
        isodd(x[3] - 1) && (G[4][x] = -G[4][x])
    end
    return G
end

"A JuliaQCD field holding the links `F` (through the variant under test)."
function jq_gauge(F, N, L, path)
    U = gauge_configuration(L; colors=N, start=:cold, process_grid=(1, 1, 1, 1))
    set_links!(U, LR.to_host(jq_links(F)), path)
    return U
end

"JuliaQCD staggered operator and work fields."
function jq_dirac(U; mass, bc)
    x = staggered_field(U; bc=jq_bc(bc))
    return (Dirac_operator(U, x, staggered_parameters(; mass=jq_mass(mass), bc=jq_bc(bc))), x, similar(x))
end
jq_apply(op, χ; dagger=false) = apply_juliaqcd(op[1], op[2], op[3], χ; dagger)
jq_matrix(U; mass, bc) = staggered_dirac_matrix(U; mass=jq_mass(mass), bc=jq_bc(bc))

"Rough field: each link exp(s X) with X a Gaussian element of the algebra."
function rough_field(rng, G, L; s=0.6)
    gens = generators(G)
    return [[exp(s * sum(randn(rng) * Ta for Ta in gens)) for _ in CartesianIndices(L)] for _ in 1:4]
end

relerr(a, b) = maximum(abs.(a .- b)) / maximum(abs.(b))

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

"Distance of the nev computed low modes to the reference spectrum, and of their |λ| to the nev smallest |λ|."
function compare_low_modes(vals, λref, nev)
    length(vals) >= nev || return (Inf, Inf)
    return (match_spectra(λref, vals), maximum(abs.(sort(abs.(vals))[1:nev] .- sort(abs.(λref))[1:nev])))
end

"First line of an error message, shortened."
function errline(e)
    lines = filter(!isempty, strip.(split(sprint(showerror, e), '\n')))
    t = string(nameof(typeof(e)))
    s = isempty(lines) ? t : startswith(first(lines), t) ? first(lines) : t * ": " * first(lines)
    return String(s[1:min(end, 140)])
end

"QCDMeasurements' staggered correlators, or the error message if it throws."
function try_mesons(U; mass, bc, momenta, source)
    try
        # other phases than the default go through QCDMeasurements' keyword
        m = bc == (1, 1, 1, -1) ? staggered_meson_measurement(U; mass, momenta, source) :
            MesonCorrelatorMeasurement(U; fermiontype="Staggered", mass, channels=1:8, momenta,
                correlation_axis=4, source_position=source, eps_CG=1e-20, MaxCGstep=10000,
                verbose_level=0, BoundaryCondition=collect(bc))
        return get_value(measure(m, U)), solver_residual(m), ""
    catch e
        return nothing, NaN, "error: " * errline(e)
    end
end

# The M1–M8 sign masks along the last direction (SIMULATeQCD's measureHadrons),
# written out here independently of QCDMeasurements.
const MASKS = Dict(:M1_scalar => (1, 1, 1, 0), :M2_pseudoscalar => (0, 0, 0, 0),
    :M3_axial_1 => (0, 1, 1, 0), :M4_axial_2 => (1, 0, 1, 0), :M5_axial_3 => (1, 1, 0, 0),
    :M6_vector_1 => (1, 0, 0, 0), :M7_vector_2 => (0, 1, 0, 0), :M8_vector_3 => (0, 0, 1, 0))

"Worst relative difference over the eight channels of `jq` from the reference propagator S."
function compare_channels(jq, S, src, moms)
    worst, worst_name = 0.0, ""
    for (name, mask) in MASKS
        ref = FR.staggered_meson_correlator(S, src, mask; momenta=moms)
        d = relerr(jq[name], ref)
        d > worst && ((worst, worst_name) = (d, String(name)))
    end
    return worst, worst_name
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
    check_keys(a, ("colors", "json", "lattice", "mass", "mutation", "nev", "nr", "seed", "workdir"))
    N = getarg(a, "colors", 3)
    L = getarg(a, "lattice", (4, 4, 4, 6))
    m = getarg(a, "mass", 0.2)
    nev = getarg(a, "nev", 10)
    Nr = getarg(a, "nr", 20)
    seed = getarg(a, "seed", 2024)
    workdir = mkpath(getarg(a, "workdir", mktempdir()))
    MUTATION[] = getarg(a, "mutation", "none")
    MUTATION[] == "none" || println("!! mutation = ", MUTATION[], " (deliberately broken)")
    length(L) == 4 || error("four dimensions only")
    all(iseven, L) || error("staggered fermions need even lattice extents")
    bc = (1, 1, 1, -1)
    G = SU(N)
    rng = Xoshiro(seed)
    tol = 1e-10
    V = prod(L)
    n = N * V
    t_start = time()
    println("== check_staggered: SU($N), lattice ", join(L, "x"), " (dimension $n), mass = $m, boundary phases $bc")

    F = rough_field(rng, G, L)
    U = jq_gauge(F, N, L, joinpath(workdir, "rough.jld2"))
    χ = randn(rng, ComplexF64, N, 1, L...)
    op = jq_dirac(U; mass=m, bc)

    # 1. round trip
    rt = maximum(abs.(get_fermion(set_fermion!(op[2], χ)) .- χ))
    phases = Tuple(real.(op[2].f.phases))
    record("staggered field round trip and boundary phases", rt == 0 && phases == bc,
        @sprintf("max |Δχ| = %.1e, phases %s", rt, phases); max_dchi=rt, phases=phases)

    # 2. D and D† against the reference
    e1 = relerr(jq_apply(op, χ), FR.apply_staggered(F, χ; mass=m, bc))
    e2 = relerr(jq_apply(op, χ; dagger=true), FR.apply_staggered(F, χ; mass=m, bc, dagger=true))
    record("D χ and D† χ equal the reference", max(e1, e2) <= tol,
        @sprintf("relative difference %.1e, %.1e", e1, e2);
        relative_difference_D=e1, relative_difference_Ddag=e2, tolerance=tol)

    # 3, 4. structure of the matrix
    t0 = time()
    Ds = jq_matrix(U; mass=m, bc)
    tb = time() - t0
    M = Matrix(Ds)
    herm = maximum(abs.((M + M') / 2 - m * I))
    record("D = m + D_KS, D_KS anti-Hermitian", herm <= 1e-14,
        @sprintf("max |(D + D†)/2 − m| = %.1e", herm); max_difference=herm, tolerance=1e-14)
    ε = [FR.staggered_epsilon(x) for c in 1:N, x in CartesianIndices(L)][:]
    epsh = maximum(abs.(ε .* M .* ε' .- M'))
    record("ε D ε = D†", epsh <= 1e-14, @sprintf("max |εDε − D†| = %.1e", epsh);
        max_difference=epsh, tolerance=1e-14)

    # 5. gauge covariance
    g = [random_element(rng, G) for _ in CartesianIndices(L)]
    Ug = jq_gauge(LR.gauge_transform(F, g), N, L, joinpath(workdir, "gauge.jld2"))
    color_apply(ψ) = (out = similar(ψ); for x in CartesianIndices(L); out[:, 1, x] = g[x] * ψ[:, 1, x]; end; out)
    e = relerr(jq_apply(jq_dirac(Ug; mass=m, bc), color_apply(χ)), color_apply(jq_apply(op, χ)))
    record("gauge covariance", e <= tol, @sprintf("relative difference %.1e", e);
        relative_difference=e, tolerance=tol)

    # 6. free spectrum
    F0 = [[Matrix{ComplexF64}(I, N, N) for _ in CartesianIndices(L)] for _ in 1:4]
    U0 = jq_gauge(F0, N, L, joinpath(workdir, "free.jld2"))
    λ0 = eigvals(Matrix(jq_matrix(U0; mass=m, bc)))
    d0 = match_spectra(λ0, FR.free_staggered_spectrum(L, m; bc, n=N))
    record("free field: spectrum = m ± i(Σ sin² p)^½", d0 <= tol,
        @sprintf("%d eigenvalues, max distance %.1e", n, d0); max_distance=d0, tolerance=tol)

    # 7. matrix and spectrum against the reference
    Mref = FR.dense_matrix(v -> FR.apply_staggered(F, v; mass=m, bc), (N, 1, L...))
    em = maximum(abs.(M .- Mref))
    λref = eigvals(Mref)
    dλ = match_spectra(eigvals(M), λref)
    record("matrix of D and all eigenvalues = reference", em <= 1e-14 && dλ <= tol,
        @sprintf("max |ΔD_ij| = %.1e (%d nonzeros, built in %.1f s); eigenvalues %.1e; smallest |λ| %.4f",
            em, nnz(Ds), tb, dλ, minimum(abs, λref));
        max_matrix_difference=em, matrix_tolerance=1e-14, max_distance=dλ, tolerance=tol, dimension=n)

    # 8. Arpack shift-invert
    t0 = time()
    vals = QCDMeasurements.Arpack.eigs(Ds; nev, ncv=max(20, 4nev), sigma=0.0)[1]
    d, mm = compare_low_modes(vals, λref, nev)
    record("Arpack sigma=0 = the $nev smallest |λ|", d <= tol && mm <= tol,
        @sprintf("distance %.1e, |λ| %.1e; |λ| from %.4f to %.4f; %.1f s", d, mm,
            minimum(abs, vals), maximum(abs, vals), time() - t0);
        max_distance=d, max_abs_difference=mm, tolerance=tol, nev=nev)

    # 9, 10. meson correlators on the rough field
    src = (2, 1, 3, 2)
    moms = [(0, 0, 0), (1, 0, 0), (0, 1, 1)]
    t0 = time()
    S, res = FR.staggered_propagator(F, src; mass=m, bc)
    jq, resj, err = try_mesons(U; mass=jq_mass(m), bc=jq_bc(bc), momenta=moms, source=src)
    if jq === nothing
        record("M1–M8 × 3 momenta = reference", false, err; error=err)
        record("Goldstone pion (M2) positive", false, err; error=err)
    else
        qmasks = Dict(ch.name => ch.parity_mask for ch in simulateqcd_staggered_channels(4))
        same_masks = qmasks == MASKS
        worst, wname = compare_channels(jq, S, src, moms)
        record("M1–M8 × 3 momenta = reference", worst <= 1e-9 && same_masks,
            @sprintf("worst %s %.1e; masks as in the table: %s; residuals JuliaQCD %.0e, reference %.0e; %.0f s",
                wname, worst, same_masks ? "yes" : "NO", resj, res, time() - t0);
            worst=worst, worst_channel=wname, tolerance=1e-9, same_masks=same_masks)
        pp = real.(jq[:M2_pseudoscalar][:, 1])
        record("Goldstone pion (M2) positive", all(>(0), pp), @sprintf("min C(Δt) = %.2e", minimum(pp));
            min_correlator=minimum(pp))
    end

    # 11. free correlators
    S0 = FR.free_staggered_propagator(L, m, src; bc, n=N)
    jq0, res0, err0 = try_mesons(U0; mass=jq_mass(m), bc=jq_bc(bc), momenta=moms, source=src)
    if jq0 === nothing
        record("free field: M1–M8 = Fourier sum", false, err0; error=err0)
    else
        worst, wname = compare_channels(jq0, S0, src, moms)
        record("free field: M1–M8 = Fourier sum", worst <= 1e-9,
            @sprintf("worst %s %.1e (JuliaQCD residual %.0e)", wname, worst, res0);
            worst=worst, worst_channel=wname, tolerance=1e-9)
    end

    # 12. chiral condensate
    Ainv = inv(Mref)
    exact = real(tr(Ainv)) / V
    sigma = sqrt((sum(abs2, Ainv) - sum(abs2, diag(Ainv))) / Nr) / V
    nfs = (4, 2)
    vals_cc = Float64[]
    replica = Float64[]
    err_cc = ""
    for Nf in nfs
        try
            cc = ChiralCondensateMeasurement(U; fermiontype="Staggered", mass=jq_mass(m), Nf, Nr,
                eps_CG=1e-20, MaxCGstep=10000, verbose_level=0)
            Random.seed!(seed + 7)
            push!(vals_cc, get_value(measure(cc, U)))
            # the same Z4 vectors, drawn again from the same global seed
            Random.seed!(seed + 7)
            r = staggered_field(U; bc)
            acc = 0.0
            for _ in 1:Nr
                LatticeDiracOperators.Z4_distribution_fermi!(r)
                rv = get_fermion(r)[:]
                acc += real(dot(rv, Ainv * rv))
            end
            push!(replica, Nf / 4 * acc / (Nr * V))
        catch e
            err_cc = "error: " * errline(e)
            break
        end
    end
    if isempty(err_cc)
        drep = maximum(abs.(vals_cc .- replica) ./ abs.(replica))
        z = (vals_cc[1] - exact) / sigma
        record("condensate = reference with the same Z4 noise", drep <= 1e-8,
            @sprintf("Nf = 4: %.8f vs %.8f, Nf = 2: %.8f vs %.8f; max relative difference %.1e",
                vals_cc[1], replica[1], vals_cc[2], replica[2], drep);
            juliaqcd=vals_cc, reference=replica, nf=collect(nfs), max_relative_difference=drep, tolerance=1e-8)
        record("condensate within 5σ of Re tr D⁻¹ / V", abs(z) < 5,
            @sprintf("%.5f vs exact %.5f, σ = %.5f (%d noise vectors): %.1fσ", vals_cc[1], exact, sigma, Nr, z);
            value=vals_cc[1], exact=exact, sigma=sigma, z=z, max_sigma=5, noise_vectors=Nr)
    else
        record("condensate = reference with the same Z4 noise", false, err_cc; error=err_cc)
        record("condensate within 5σ of Re tr D⁻¹ / V", false, err_cc; error=err_cc)
    end

    # 13. EigenvalueMeasurement
    out = String[]
    ok = true
    Ul = legacy_field(jq_links(F), N, L)
    for (tag, field, kw) in (("v1", U, (; nev)), ("older", Ul, (; nev)),
        ("older exact", Ul, (; nev=n, solver="exact")))
        vals, err = try_eigen(field; fermiontype="Staggered", mass=jq_mass(m), kw...)
        if vals === nothing
            push!(out, "$tag: stops, " * err)
        elseif kw.nev == n
            d = match_spectra(vals, λref)
            ok &= d <= 1e-8
            push!(out, @sprintf("%s: works, all %d eigenvalues to %.1e", tag, n, d))
        else
            d, mm = compare_low_modes(vals, λref, nev)
            ok &= d <= 1e-8
            push!(out, @sprintf("%s: works, eigenvalues of D to %.1e; the %d smallest |λ|: %s", tag, d, nev,
                mm <= 1e-8 ? "yes" : "no"))
        end
    end
    record("EigenvalueMeasurement Staggered: stops or = ref", ok, join(out, "; "); details=out)

    ok = all(r -> r[2], RESULTS)
    println(@sprintf("%s (%.0f s)", ok ? "ALL PASS" : "SOME CHECKS FAILED", time() - t_start))
    return ok
end

exit(run_with_report(main, ARGS, "check_staggered") ? 0 : 1)
