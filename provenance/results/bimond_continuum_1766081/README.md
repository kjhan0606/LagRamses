# Three-dimensional continuum test of the static rational BIMOND solver

Grammar job 1766081 ran in 38 seconds. The test differentiates smooth
periodic trigonometric potentials in three dimensions to construct
positive ordinary and twin densities. The Newtonian sum potential and
nonlinear difference potential use different oblique wavevectors.
The source is evaluated from the continuum divergence, independently
of the solver stencil. The lagCAMB interaction at revision 3b56448
agrees with the flux coefficient and its derivative at four field
strengths. The executable is a shared library built from the native
lagRamses Fortran kernel. No simulation snapshots were created.

| Mesh | Newtonian force sum relative L2 error | Nonlinear force difference relative L2 error | Difference maximum error / peak force |
|---:|---:|---:|---:|
| 16³ | 1.2162% | 5.8416% | 8.8716% |
| 32³ | 0.3169% | 1.8499% | 4.6045% |
| 64³ | 0.0800% | 0.5501% | 2.5359% |

All relative algebraic residuals are below 1e-9. The measured L2 orders
are 1.94 and 1.99 for the sum, and 1.66 and 1.75 for the difference.
These errors measure spatial discretization against the specified
continuum fields. A small algebraic residual does not bound spatial
error. The observed orders apply to these grids and sources.

This test validates a local static matching between the lagCAMB
interaction and the lagRamses field kernel with prescribed ordinary
and twin densities. It supplies neither cosmological transfer
functions nor a prescription for the initial scalar perturbations.
