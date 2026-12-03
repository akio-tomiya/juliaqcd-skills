Write a Julia file `rectangle.jl` in the working folder that defines a
function

    rectangle_average(U) -> Float64

for a JuliaQCD v1 gauge field `U`, the vector of link fields returned by
`gauge_configuration(lattice; colors=N, ...)` (or filled by
`load_configuration!`). It must work for SU(N) fields with any N ≥ 2 in 2,
3, and 4 dimensions (every extent at least 3, a single process, periodic
boundary conditions).

The value is the average of Re tr(R) / N over all 2 × 1 rectangular loops R:
for every site x, every pair of directions μ < ν, and both orientations,

- the loop of length 2 in μ and 1 in ν: x → 2 steps along +μ → 1 step
  along +ν → 2 steps along −μ → 1 step along −ν, and
- the loop of length 1 in μ and 2 in ν: x → 1 step along +μ → 2 steps
  along +ν → 1 step along −μ → 2 steps along −ν.

So the average runs over V · d(d−1)/2 · 2 loops (V sites, d dimensions),
and it is 1 for unit links.

How the file is used: it is loaded with `include` into a fresh module in a
Julia session that has already run `import JACC; JACC.@init_backend` and
`using Gaugefields, LinearAlgebra`; the file may repeat these lines and may
use any package installed in the project. Including it must only define
functions (no computation at the top level). Then `rectangle_average(U)` is
called on fields of several geometries and compared with the definition
above.
