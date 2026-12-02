# Helpers for Wilson, Wilson–clover, and staggered fermions on JuliaQCD v1
# (LatticeDiracOperators, QCDMeasurements). Load after Gaugefields and
# measure_common.jl. Four dimensions only.

using LatticeDiracOperators
using QCDMeasurements
using LinearAlgebra
using SparseArrays

"The 16 local meson channels, in the order of standard_local_meson_channels()."
const MESON_CHANNELS = ["scalar", "pseudoscalar",
    "vector_1", "vector_2", "vector_3", "vector_4",
    "axial_1", "axial_2", "axial_3", "axial_4",
    "tensor_12", "tensor_13", "tensor_14", "tensor_23", "tensor_24", "tensor_34"]

"Index ranges of the interior (halo excluded) of a v1 fermion field."
function fermion_ranges(x)
    nw = x.f.nw
    return (Colon(), Colon(), (nw+1:nw+n for n in (x.NX, x.NY, x.NZ, x.NT))...)
end

"""
    fermion_field(U; bc=(1, 1, 1, -1))

A Wilson fermion field on the lattice of `U` with boundary phases `bc`.

In LatticeDiracOperators 1.1 the phases that act are those stored in the
field (`x.f.phases`). In 1.1.4 the `"boundarycondition"` entry of the
operator's parameters is not used, and `Initialize_pseudofermion_fields(U[1],
"Wilson"; boundarycondition=...)` drops the keyword and always gives
(1, 1, 1, −1); from 1.1.5 the keyword is passed on and a mismatch raises an
error. The direct constructor here works in every version.
"""
function fermion_field(U; bc=(1, 1, 1, -1))
    x = LatticeDiracOperators.Dirac_operators.Initialize_WilsonFermion(U[1];
        nowing=true, boundarycondition=collect(bc))
    x.f.phases == collect(bc) || error("fermion field has phases $(x.f.phases), asked for $bc")
    return x
end

"Write ψ[c, α, x, y, z, t] into the field `x` and fill its halo."
function set_fermion!(x, ψ)
    A = zeros(eltype(x.f.A), size(x.f.A))
    A[fermion_ranges(x)...] = ψ
    copyto!(x.f.A, A)
    set_wing_fermion!(x)
    return x
end

"The field `x` as an array ψ[c, α, x, y, z, t]."
get_fermion(x) = Array(x.f.A)[fermion_ranges(x)...]

"""
    dirac_parameters(; κ, cSW=0.0, bc=(1, 1, 1, -1), r=1.0)

Parameters for `Dirac_operator`: Wilson when `cSW == 0`, Wilson–clover
otherwise. Convention: D = 1 − κ H (− κ c_SW Σ_{μ<ν} γ_μγ_ν F_μν), the
hopping parameter κ = 1/(2 m₀ + 8r).
"""
dirac_parameters(; κ, cSW=0.0, bc=(1, 1, 1, -1), r=1.0) = Dict{String,Any}(
    "Dirac_operator" => cSW == 0 ? "Wilson" : "WilsonClover",
    "κ" => κ, "r" => r, "cSW" => cSW, "boundarycondition" => collect(bc),
    "eps_CG" => 1e-14, "MaxCGstep" => 5000, "verbose_level" => 0)

"D ψ (or D† ψ) with a JuliaQCD operator `D` on arrays, through the work fields `x`, `y`."
function apply_juliaqcd(D, x, y, ψ; dagger=false)
    set_fermion!(x, ψ)
    mul!(y, dagger ? D' : D, x)
    return get_fermion(y)
end

"""
    meson_measurement(U; κ, cSW=0.0, bc=(1, 1, 1, -1), channels=MESON_CHANNELS,
                      momenta=[(0, 0, 0)], source=(1, 1, 1, 1), eps_CG=1e-20)

QCDMeasurements' connected local meson correlators from a point source at
`source`, along the last direction. `get_value(measure(m, U))` is a Dict from
channel name (Symbol) to a matrix indexed by Δt = 0, …, L₄ − 1 and momentum.
QCDMeasurements 1.0.1 accepts only the default phases (1, 1, 1, −1); others
stop with an AssertionError when measured.

`eps_CG` bounds the squared residual: the QCDMeasurements default 1e-14
leaves a true relative residual of about 1e-7. The default here, 1e-20,
gives about 1e-10. `solver_residual(m)` returns the worst true relative
residual of the last measurement.
"""
meson_measurement(U; κ, cSW=0.0, bc=(1, 1, 1, -1), channels=MESON_CHANNELS,
    momenta=[(0, 0, 0)], source=(1, 1, 1, 1), eps_CG=1e-20) =
    MesonCorrelatorMeasurement(U;
        fermiontype=cSW == 0 ? "Wilson" : "WilsonClover", κ, cSW,
        channels, momenta, correlation_axis=4, source_position=source,
        BoundaryCondition=collect(bc), eps_CG, MaxCGstep=10000,
        verbose_level=0)

"Trajectory numbers and paths of the checkpoints of a run folder, in trajectory order."
function checkpoints(run)
    dir = joinpath(run, "checkpoints")
    files = filter(f -> occursin(r"^conf_\d+\.jld2$", f), readdir(dir))
    trajs = [parse(Int, match(r"\d+", f).match) for f in files]
    p = sortperm(trajs)
    return trajs[p], joinpath.(dir, files[p])
end

"Worst true relative residual |D x − b|/|b| of the last solves of a meson measurement."
solver_residual(m) = maximum(d.true_relative_residual for d in get_solver_diagnostics(m))

"""
    dirac_matrix(U; κ, cSW=0.0, bc=(1, 1, 1, -1))

The JuliaQCD Wilson (`cSW == 0`) or Wilson–clover operator on the links `U`
as a sparse matrix: column j is D applied to the j-th unit vector, in the
order of ψ[c, α, x, y, z, t]. Works on the fields of `gauge_configuration`
and `load_configuration!`, where QCDMeasurements' `EigenvalueMeasurement`
stops with an error (`check_eigen.jl`). 12V applications of D; the cost
grows like V². Eigenvalues: `eigvals(Matrix(Ds))` for all of them (tiny
lattices only), or `QCDMeasurements.Arpack.eigs(Ds; nev, which=:SM)` for the
nev smallest in magnitude.
"""
function dirac_matrix(U; κ, cSW=0.0, bc=(1, 1, 1, -1))
    x = fermion_field(U; bc)
    D = Dirac_operator(U, x, dirac_parameters(; κ, cSW, bc))
    return operator_matrix(D, x)
end

"Sparse matrix of the JuliaQCD operator `D` acting on fields like `x` (column j = D e_j)."
function operator_matrix(D, x)
    y = similar(x)
    sz = size(get_fermion(x))
    n = prod(sz)
    rows, cols, vals = Int[], Int[], ComplexF64[]
    e = zeros(ComplexF64, sz)
    for j in 1:n
        e[j] = 1
        col = apply_juliaqcd(D, x, y, e)
        e[j] = 0
        for i in eachindex(col)
            iszero(col[i]) && continue
            push!(rows, i)
            push!(cols, j)
            push!(vals, col[i])
        end
    end
    return sparse(rows, cols, vals, n, n)
end

"""
    measurement_links(U, smearing)

The links the valence quarks see: `U` itself when `smearing === nothing`,
otherwise its stout smearing with `smearing = stout_smearing(U; rho,
smear_iterations)`, by the same Gaugefields calls as the HMC of
`juliaqcd-generate/scripts/fermion_hmc.jl`. The returned field is reused by
the next call.
"""
measurement_links(U, ::Nothing) = U
function measurement_links(U, s)
    Gaugefields.link_smear!(s.Us, U, s.cache)
    return s.Us
end

"""
    stout_smearing(U; rho, smear_iterations)

Work space for `measurement_links`: `nothing` for `rho == 0`, otherwise
`smear_iterations` stout steps with parameter ρ on all links, as in
`fermion_setup` of `fermion_hmc.jl`.
"""
function stout_smearing(U; rho, smear_iterations)
    rho > 0 || return nothing
    sm = Gaugefields.StoutSmearing(; rho, iterations=smear_iterations)
    return (; cache=Gaugefields.LinkSmearingCache(U, sm), Us=similar(U))
end

# ---------------------------------------------------------------- staggered

"""
    staggered_field(U; bc=(1, 1, 1, -1))

A staggered fermion field (one component per color) on the lattice of `U`
with boundary phases `bc`. `get_fermion` returns it as χ[c, 1, x, y, z, t].
In LatticeDiracOperators 1.1.8 the operator checks that its
`"boundarycondition"` equals the phases stored in the field.
"""
function staggered_field(U; bc=(1, 1, 1, -1))
    x = Initialize_pseudofermion_fields(U[1], "staggered"; boundarycondition=collect(bc))
    collect(x.f.phases) == collect(bc) || error("staggered field has phases $(x.f.phases), asked for $bc")
    return x
end

"""
    staggered_parameters(; mass, bc=(1, 1, 1, -1))

Parameters for `Dirac_operator`: the one-link staggered operator
D = m + ½ Σ_μ η_μ (U_μ χ(x+μ̂) − U_μ(x−μ̂)† χ(x−μ̂)) (FermionReference.jl).
"""
staggered_parameters(; mass, bc=(1, 1, 1, -1)) = Dict{String,Any}(
    "Dirac_operator" => "staggered", "mass" => mass, "boundarycondition" => collect(bc),
    "eps_CG" => 1e-14, "MaxCGstep" => 5000, "verbose_level" => 0)

"""
    staggered_dirac_matrix(U; mass, bc=(1, 1, 1, -1))

The JuliaQCD staggered operator on the links `U` as a sparse matrix, in the
order of χ[c, 1, x, y, z, t]; N V applications of D. Use it with
`eigvals(Matrix(Ds))` (all eigenvalues, small lattices) or
`QCDMeasurements.Arpack.eigs(Ds; nev, sigma=0.0)` (the nev smallest |λ|,
shift-invert). QCDMeasurements' `EigenvalueMeasurement` does not work on
the fields of `gauge_configuration` (`check_staggered.jl`).
"""
function staggered_dirac_matrix(U; mass, bc=(1, 1, 1, -1))
    x = staggered_field(U; bc)
    D = Dirac_operator(U, x, staggered_parameters(; mass, bc))
    return operator_matrix(D, x)
end

"""
    staggered_meson_measurement(U; mass, channels=1:8, momenta=[(0, 0, 0)],
                                source=(1, 1, 1, 1), eps_CG=1e-20)

QCDMeasurements' local staggered meson correlators M1–M8 (sign masks of
`simulateqcd_staggered_channels`; M2_pseudoscalar is the Goldstone pion)
from a point source at `source`, along the last direction. The keys of
`get_value(measure(m, U))` are the channel names (`:M2_pseudoscalar`, …).
Boundary phases: (1, 1, 1, −1) only; QCDMeasurements 1.0.2 does not pass
other phases to the staggered field and the operator then stops.
"""
staggered_meson_measurement(U; mass, channels=1:8, momenta=[(0, 0, 0)],
    source=(1, 1, 1, 1), eps_CG=1e-20) =
    MesonCorrelatorMeasurement(U; fermiontype="Staggered", mass, channels, momenta,
        correlation_axis=4, source_position=source, eps_CG, MaxCGstep=10000,
        verbose_level=0)
