# Sensitivity to the force mesh at both infrared origins

The [input masks and fluxes](../eso_pair_sources_1751832/README.md)
and [nominal force solution](../eso_pair_forces_1751856/README.md)
define the source model. The [interval method](../eso_pair_ml_1751907/README.md)
applies to linear Newtonian components only. The same 64 kpc periodic
box and 125 pc source plane enter both calculations. The force grid
spacing decreases from 250 to 125 pc. Each stellar field and each
of two gas fields are recomputed independently for both infrared
origins. The fine grid does not retest the dynamical centres or solve
the nonlinear QUMOND equation at a new stellar mass.

Grammar 1751940 completed on grammar007 in 69 s with a peak step RSS
of 10646584 KiB. Both maps refer to the same infrared centre in each
galaxy. The table uses the most favourable covered triplet for each
range of stellar M/L. The opposing discrepancy must satisfy all 11
ray pairs at each of three radii, both maps, and both frames.

| Galaxy | Mesh spacing | All positive constant M/L | M/L from 0.3 to 0.7 |
| --- | ---: | ---: | ---: |
| ESO 300-G014 | 250 pc | 0.18974 dex | 0.20279 dex |
| ESO 300-G014 | 125 pc | 0.29023 dex | 0.31031 dex |
| ESO 302-G014 | 250 pc | 0.42667 dex | 0.74606 dex |
| ESO 302-G014 | 125 pc | 0.74391 dex | No nonnegative solution |

The [fine-grid bounds](products/limits.csv) exceed both matching
tolerances. The required discrepancy changes appreciably with spacing.
For ESO 300-G014 the most favourable middle radius shifts from 152
to 136 arcsec. The exclusion at 0.05 dex persists on both meshes.
The numerical values have not converged. Both tests use the same box
size and truncated stellar aperture. Neither test evaluates outer
stellar light, molecular gas, distance errors, or a change in disc
orientation. The result cannot rank QUMOND against halo models.

See the [independent calculation in the original mass-to-light
variable](../eso_pair_frames_1751956/README.md) for separate reference
frames and the positivity condition.
