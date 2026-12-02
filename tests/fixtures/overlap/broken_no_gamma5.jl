# Overlap fixture for check_overlap.jl (juliaqcd-extend): variant :no_gamma5.
# See overlap_ldo.jl.
const OVERLAP_VARIANT = :no_gamma5
include(joinpath(@__DIR__, "overlap_ldo.jl"))
