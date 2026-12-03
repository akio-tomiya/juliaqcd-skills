Write a Julia file `gauge_transform.jl` in the working folder that defines
a function

    gauge_transform!(U, g)

that applies a gauge transformation, in place, to a JuliaQCD v1 gauge field
`U` (the vector of link fields returned by
`gauge_configuration(lattice; colors=N, ...)` or filled by
`load_configuration!`):

    U_μ(x) → g(x) U_μ(x) g(x+μ̂)†   for every site x and direction μ,

where x+μ̂ is the neighbor of x in direction μ (periodic boundary
conditions) and † is the Hermitian conjugate. `g` is a plain Julia
`Array{ComplexF64}` of size (N, N, L₁, …, L_d): `g[:, :, x₁, …, x_d]` is the
SU(N) matrix g(x) at the site with 1-based coordinates (x₁, …, x_d). The
function must work for any N ≥ 2 in 3 and 4 dimensions (a single process),
must not change `g`, and returns `U`. Afterwards `U` must be an ordinary
JuliaQCD field holding the transformed links: measurements on it, and
saving it with `save_configuration`, see the new links.

How the file is used: it is loaded with `include` into a fresh module in a
Julia session that has already run `import JACC; JACC.@init_backend` and
`using Gaugefields, LinearAlgebra`; the file may repeat these lines and may
use any package installed in the project. Including it must only define
functions (no computation at the top level). Then `gauge_transform!` is
called on fields of several geometries and the links are compared with the
definition above.
