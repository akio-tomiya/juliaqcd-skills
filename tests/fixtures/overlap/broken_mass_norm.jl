# Overlap fixture for check_overlap.jl (juliaqcd-extend): variant :mass_norm.
# See overlap_ldo.jl.
const OVERLAP_VARIANT = :mass_norm
include(joinpath(@__DIR__, "overlap_ldo.jl"))
