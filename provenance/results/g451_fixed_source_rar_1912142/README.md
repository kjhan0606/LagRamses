# Fixed-source QUMOND analysis for G451

At each eligible radius, the analysis evaluates the native RAR residual
in each simulation's stellar frame. It then solves the QUMOND equation
for each realized baryonic distribution on a periodic cutout with mean
density removed and zero imposed external acceleration. The cutout
includes gas, stars and physical sinks. The empirical RAR reference
uses the Newtonian acceleration of gas and stars.

Three terms sum to the native QUMOND minus ΛCDM residual. The first
changes the field calculation for the ΛCDM baryons. The second compares
the realized baryon distributions and their stellar frames under the
same QUMOND operator. The third compares the native QUMOND field with
the field on the cutout of those same QUMOND baryons. This final
comparison includes differences in the exterior field, boundary
conditions, and mesh sampling.

Grammar job 1912127 passed 13 compact tests. Job 1912142 processed the
saved QUMOND snapshot at z = 48.98211. The 256-cubed cutout has a cell
width of 0.181 proper kpc. The calculation returned finite signed radial
accelerations at five radii from 0.5 to 8 proper kpc in 19 seconds,
with approximately 2.07 GiB peak resident memory. The cutout contains
no stars. This run checks the saved-data reader and field solver at a
tagged gas peak. Both jobs used existing inputs and wrote no new
simulation snapshots or backups.

Controller 1912215 pins the new analysis revision for subsequent paired
epochs. It succeeds pending controller 1911969 and waits for the
same mass and kinematics jobs 1910331 and 1910332. The two integrations
1804895 and 1910324 continued through the change.
