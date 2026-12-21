# Cell widths and disc rotation-curve sampling in the 25 Mpc/h zooms

The six native first-step logs for G434, G451 and G470 reach level 12 from the z=99 initial conditions. All six effective ΛCDM and QUMOND inputs allow refinement through level 20. The box is 25 comoving Mpc/h with h = 0.6736. At z=0 the proper cell width would be 70.79 pc at level 19 and 35.39 pc at level 20. The later distributions of refined cells across discs remain to be measured. The same widths apply to the other three candidates if evolved with the same box and levels.

Two infinitesimally thin concentric rings in a common plane cannot share a cubic leaf cell if their radial separation exceeds the cell diagonal. The reverse triangle inequality bounds the distance between any two ring points from below by the separation in radius. Every distance inside a cube is at most its diagonal. For the bound to apply on an adaptive mesh, the width bound must cover every sampled cell. The level reported here is the coarsest level satisfying this orientation-independent sufficient condition at z=0. Each line of pairs.csv uses an adjacent pair of catalogue radii. We impose no condition based on velocities.

| Radius selection | Pairs guaranteed distinct at level 19 | At level 20 | Level sufficient for all pairs |
| --- | ---: | ---: | ---: |
| NGC 2403, full SPARC | 34/72 | 72/72 | 20 |
| NGC 2403, compiled pilot | 34/63 | 63/63 | 20 |
| NGC 7793, full SPARC | 28/45 | 28/45 | 22 |
| NGC 7793, compiled pilot | 24/24 | 24/24 | 19 |
| NGC 1744, outer annuli | 5/5 | 5/5 | 17 |
| DDO 47, outer annuli | 6/6 | 6/6 | 18 |

The 17 gaps below the level-20 cell diagonal in NGC 7793 are confined to 0.11–0.70 kpc in the full catalogue. The published radii there differ by 30 or 40 pc. All belong to the high-resolution optical data outside the [compiled pilot](../ngc7793_rotation_provenance_20261202/). An individual pair below the bound can still fall in distinct cells. Cell separation alone establishes neither observational independence nor converged gravity. In particular, interpolation or the force solver can couple locations across cell boundaries. Use actual leaf IDs and compare radial accelerations at successive resolutions when zoom discs form. The level-22 entry extrapolates the geometry only. The present six runs have a ceiling of 20.

Grammar job 1804354 read the radius columns from the [disc apertures](../zoom_disc_radii_1804345/) and the pilot selections, plus the initial configurations and first-step logs. The run produced the pair list, per-level counts, and geometry table without writing a simulation snapshot. The output manifest covers the archived scripts and tables. The input manifest refers to the Grammar working directory.
