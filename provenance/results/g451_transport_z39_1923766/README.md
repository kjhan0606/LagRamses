# Gas motion in the G451 pair at redshift 39

The [mass and ring comparison](../g451_pair_update_1923299/) covers
the original 2,015 parent cells. The tests below use restricted samples.
Both zooms used LLF after redshift 48.98. The earlier interval used
HLLC. The two models differ in their initial density and velocity fields,
expansion histories and gravitational sources.

* [Fixed volumes](g451_proper_density_1923666/densities.json) cover
  2,008 complete parents or 8,224,768 cells on the level-12 mesh.
  Between redshifts 48.98 and 39, physical density fell in every
  cell. The largest ratios of final to initial physical density
  were 0.920 in ΛCDM and 0.510 in QUMOND.
* [Gas paths](g451_pathlines_1923766/paths.json) end at 6,826,573
  common positions. The density in units of the cosmic mean rose
  along 59.08% of ΛCDM paths and at 51.75% of fixed positions.
  The change differed in sign at 31.46% of the positions. Requiring
  agreement with integrated convergence at both step sizes leaves
  25.69%. QUMOND shows no gains by either measure. The RMS residual
  relative to the RMS change along a path was 18.29% and 3.94% in
  ΛCDM and QUMOND. No path showed increasing physical density.
* [Output spacing](g451_path_cadence_1923793/cadence.json) covers
  6,580,876 common positions from redshift 58.83 to 39. Inserting
  the velocity field at 48.98 reverses the inferred density change
  along 0.82% of ΛCDM paths and none in QUMOND. The respective
  relative RMS residuals change from 22.85% to 23.88% and from
  13.36% to 3.63%. The test spans the flux change and does not
  isolate time integration error.

The [table check](table_check.py) uses the median inward peculiar
acceleration about each tagged peak. The homogeneous term adds
R² H₀² (Ωₘ / (2 a³) − ΩΛ) to the square of the speed for centrifugal
balance. The [entries](motion.txt) give HR, mean proper radial velocity,
absolute mean azimuthal velocity and speed for centrifugal balance in
km/s at 8 proper kpc, followed by the ratio of the last two speeds.
The expanding flow does not supply an observed rotation curve.

Verify the local records with `sha256sum --strict -c bundle.sha256`
and artifacts.sha256 in each subdirectory. The three checks reuse
the scripts from [fixed cells](../g451_proper_density_1923664/verify.py),
[paths](../g451_pathlines_1923758/verify.py) and
[output spacing](../g451_path_cadence_1923788/verify.py).
