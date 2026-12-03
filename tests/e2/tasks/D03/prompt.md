The working folder contains a Julia script, `pion.jl`, and one SU(3) gauge
configuration, `conf.jld2`, on a 4 × 4 × 4 × 8 lattice (directions x, y, z,
t; t is the fourth direction, of extent 8), saved by JuliaQCD v1.

The script is meant to compute, with JuliaQCD v1, the pion correlator of
Wilson fermions from a point source at the origin (the site whose four
indices are all 1),

    C(t) = Σ_x⃗ Σ_{a,α,b,β} |S_{aα,bβ}(x⃗, t; 0)|²,   t = 0, 1, …, L_t − 1,

where S = D⁻¹ is the quark propagator, the sum runs over the spatial sites
x⃗ of time slice t and over all colors and spins of the sink and the source,
and D is the Wilson Dirac operator in the hopping-parameter normalization

    (Dψ)(x) = ψ(x) − κ Σ_μ [(r − γ_μ) U_μ(x) ψ(x+μ̂) + (r + γ_μ) U_μ(x−μ̂)† ψ(x−μ̂)],

with κ = 0.12, r = 1, no clover term, and fermion boundary phases
(1, 1, 1, −1): periodic in x, y, z, and antiperiodic in t (a hop across the
boundary in t carries a factor −1). t = 0 is the time slice of the source.
It is run as

    julia --project=ENV pion.jl conf.jld2 answer.toml

and writes `C = [C(0), C(1), …]` to the second file.

On the unit configuration (all links equal to 1) the script's output
disagrees with the free-field correlator, which follows in closed form
from the momentum-space propagator. The script has one bug. Find it and fix
it in `pion.jl`, keeping its command line and output format. Then run the
fixed script on `conf.jld2`, so that `answer.toml` in the working folder
holds C(t) for t = 0, …, 7 in full double precision.
