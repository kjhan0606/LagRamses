# Projected-speed witnesses for NGC 1672

Grammar 1777604 uses the archived 75 continuous-halo entries from job
1777358. Each entry contains one NFW halo selected to minimize the
maximum difference between the three equivalent circular speeds. Both
predictions use the same gas map and the same fixed-source geometry.
The halo mass and concentration stay fixed across all three radii.
No observed velocities enter the calculation. The
[kinematic exposure record](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md)
qualifies the scope of future blind claims for this analyst.

For the PHANGS reference inclination of 42.6 degrees, set an illustrative
QUMOND major-axis speed to V_Q sin(i0). Project each NFW equivalent
speed as V_H sin(i_H). The selected i_H at each ring exactly reproduces
the QUMOND projected speed within floating-point tolerance. The three
angles are numerical witnesses, not an optimized bound.

At 768³ and box side 192 kpc, the five gas maps require maximum absolute
inclination adjustments between 0.304 and 0.392 degrees. For the measured
gas map, adjustments at 120, 152 and 184 arcsec are -0.335, +0.314 and
-0.308 degrees. The corresponding fixed NFW halo has mass 1.354e13 solar
masses and concentration 4.064. All combinations and witness parameters
are reported in summary.json.

The construction changes only a projection factor after solving each
fixed-source gravity problem. Equivalent speeds are calculated from the
mean radial force, not extracted from an observed velocity field. Varying
inclination consistently would also change the source deprojection, ring
positions and sampled field. Real gas can have noncircular motion and
finite beam smearing. Therefore the construction demonstrates a
conditional degeneracy, not a self-consistent fit or an observed warp.
