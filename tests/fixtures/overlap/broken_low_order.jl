# Overlap fixture for check_overlap.jl (juliaqcd-extend): variant :low_order.
# See overlap_ldo.jl.
const OVERLAP_VARIANT = :low_order
include(joinpath(@__DIR__, "overlap_ldo.jl"))
