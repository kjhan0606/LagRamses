# Recomputed NGC 1672 fields at altered global inclinations

Grammar 1777636 reran the nominal PHANGS geometry at 384³ and verified
all nine measured-gas entries against the registered baseline. Jobs
1777637 and 1777638 then shifted the common inclination of the whole
stellar and gas disc by +0.35 and -0.35 degrees. Each 768³ calculation
reprojected the stellar, atomic and molecular maps and solved the
Newtonian and QUMOND fields in the 192 kpc periodic box. They used the
same measured gas footprint and nine halo assignments as the nominal
768³ case. Grammar 1777649 checked the manifests and compared the results.

For the central halo assignment, the three-radius QUMOND-minus-NFW
contrast is 0.01072565, 0.01072708 and 0.01072367 dex for -0.35, 0 and
+0.35 degrees. Across all nine halo assignments, the largest contrast
change from the nominal calculation is 1.87e-5 dex. Mean-force equivalent
speeds and their major-axis projections are in summary.json.

The small effect concerns a single coherent inclination offset applied
to both model fields. It does not resolve the case of independently
varying ring inclinations. The earlier
[projection-only witness](../ngc1672_tilt_witness_1777604/README.md)
uses different inclinations at each ring, so the two exercises do not
contradict one another. None uses observed rotation velocities as
numerical input. See the [exposure record](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md)
for the analyst's later exposure to a public kinematic summary. Noncircular
flow, uncertain molecular gas, halo response, external field, and finite
resolution remain untested by the global-inclination calculation.
