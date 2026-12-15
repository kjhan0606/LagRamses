# DDO 168 inclination and centre scan with published velocities

Grammar array 1756144 ran 752b3e4. Tasks 0 through 7 correspond to 46.5, 51, 54, 57, 60, 63, 66 and 69 degrees. The SPARC metadata give 63 ± 6 degrees. The [other kinematic geometry](../ddo168_geometry_1755662/README.md) gives 46.5 degrees. The intermediate angles are sensitivity tests with no probability weights.

This is a development analysis. The SPARC velocity column was visible during file inspection before writing the comparison. The [three radii](../ddo168_projection_1755770/README.md) and [centre variants](../rar_bend_centres_1756100/README.md) predate that inspection. Exclude DDO 168 from independent validation.

Each run deprojects IRAC and both H I maps again using the [baseline field assumptions](../ddo168_field_1755705/README.md), including fixed PA 95.5 degrees, distance 4.25 Mpc and stellar M/L 0.5. Each 32 kpc periodic cube uses 256³ or 512³ cells. The QUMOND solution has no imposed external field. The comparison adds an analytic spherical NFW halo to Newtonian baryon gravity. The two geometries with earlier calculations replay the 64-ray original-centre fields before sampling all apertures at 512 rays. Only the measuring aperture moves within a given field.

For each model and the catalogue, take log10 acceleration at 2.06 kpc minus the linearly interpolated log10 acceleration from 1.24 and 2.89 kpc. SPARC speeds are 29.2, 44.0 and 52.9 km/s with errors 1.5, 1.1 and 1.7 km/s. A global inclination rescaling cancels in this contrast because the weights sum to zero. At fixed catalogue radii the first-order error vector is 2 w_i sigma_i / (v_i ln 10). Its quadratic form uses correlations rho raised to the ring-index separation. The three rho values are illustrative. Published radii and velocities are fixed throughout. No tilted-ring refit or correction for shifting the observed centre was made.

Each task archives profiles.csv with circular equivalents and summary.csv with contrasts in dex. Residuals use observed minus predicted values divided by the propagated observational error. [Combined analysis](../ddo168_gap_scan_1756161/README.md)
