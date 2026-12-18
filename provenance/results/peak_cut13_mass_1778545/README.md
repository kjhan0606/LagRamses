# CDM mass contrast in two zoom resolutions

Grammar 1778545 measured the same 343 comoving positions as the
[grid origin test](../peak_particle_phase_1778035/). The two snapshots
have a = 0.01007596192292711. At each radius we use the spherical
weight (1−r²/R²)³ inside R. The direct estimate sums the particle
masses times this weight. The grid estimate first assigns each mass
by cloud in cell and evaluates the weight at the native cell centres.
Both use the continuous window volume and subtract the mean background.

Each percentage is the standard deviation across sites of the indicated
L13 minus L14 difference divided by the standard deviation of the
direct L14 contrast. The assignment term is the grid difference minus
the direct difference. The terms correlate and their norms do not add.

| Physical radius (pc) | Direct | Assignment term | Grid | Direct sign matches |
|---:|---:|---:|---:|---:|
| 365 | 7.07% | 16.35% | 15.80% | 339/343 |
| 729 | 1.12% | 9.14% | 9.41% | 342/343 |
| 1458 | 0.32% | 4.80% | 4.85% | 343/343 |

At 729 pc the two particle catalogues give similar weighted contrasts.
Most of the discrepancy in the gridded contrast enters when assigning
mass and evaluating the aperture on different meshes. This statement
concerns a scalar mass statistic. The [force comparison](../peak_cut13_cross_1778323/)
uses spatial differences of vector accelerations. The two observables
have different filters and denominators.
