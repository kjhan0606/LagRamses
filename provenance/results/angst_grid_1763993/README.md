# Angular and mean response to mesh changes

Grammar 1763993 used [the three field calculations](../angst_field_1763985/README.md). The [comparison](comparison.csv) checks azimuth-independent halo acceleration, reconstructs each reported speed and requires identical source and halo masses. No observed velocities were used.

At both stellar normalizations and all three radii in both galaxies, the speed difference has the same sign on all meshes. Enlarging the box from 1536 to 2304 arcsec at 8 arcsec spacing changes the difference by at most 0.031 km/s. Halving the spacing in the original box changes it by up to 0.316 km/s. At M/L = 0.5 the two sky offsets change the difference by at most 0.107 km/s on the base mesh.

The last three columns are azimuthal standard deviations in units of 10⁻¹⁰ m/s² after removing each ring mean. They compare the change in QUMOND minus NFW-total when enlarging the box, the change when refining the grid and the fine-grid angular signal itself. At 40 arcsec in DDO 190 and M/L = 0.7, the refinement change reaches about 22 percent of the angular signal. Local features need further checks. The 360 rays are samples of a field, not independent measurements. A single refinement does not establish an asymptotic error bound.

Verify with `sha256sum -c artifacts.sha256`.
