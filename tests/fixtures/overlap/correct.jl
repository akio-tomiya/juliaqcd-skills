# Overlap fixture for check_overlap.jl (juliaqcd-extend): variant :correct.
# See overlap_ldo.jl.
const OVERLAP_VARIANT = :correct
include(joinpath(@__DIR__, "overlap_ldo.jl"))
