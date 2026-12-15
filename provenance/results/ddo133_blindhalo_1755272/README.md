# DDO 133 withheld finite halos in off-source noise

Grammar 1755272, bd674e3. The P3 injections use the [finite profiles](../ddo133_finite_halo_1754955/README.md) with peak contrasts 0.30 and 0.776 (labels cap30 and cap100). The residual quadrupole force fractions are 0.40746 and 0.000226 respectively. We replayed QUMOND and spherical spectra through both reductions at all three ages to 1e-8 km/s and reproduced their classifications. The [templates and radii](../ddo133_quadscore_1754708/README.md) remained fixed. The expanded set includes the sphere and one- and four-zone profiles at two centres. Neither finite profile is in that set.

For the full third harmonic, with the expanded set, the following counts refer to 144 placements per row of the high-contrast halo.

| Weighting | Age (Myr) | QUMOND only (false) | Halo only | Both | Neither |
|---|---:|---:|---:|---:|---:|
| Natural | 35 | 9 | 1 | 0 | 134 |
| Robust | 35 | 32 | 7 | 6 | 99 |
| Natural | 85 | 5 | 48 | 21 | 70 |
| Robust | 85 | 0 | 56 | 73 | 15 |

At 35 Myr the 30% profile gives 12 and 11 false QUMOND labels, versus 1 and 0 for the sphere. At 85 Myr both controls give zero. The high-contrast discrepancy often leads to rejection of both model families. Removing the radial trend makes 135 and 142 high-contrast cases ambiguous at 85 Myr. The 60 Myr rows in [counts](products/counts.csv) overlap the calibration age. Noise positions overlap and both reductions share observations. These counts cannot estimate population false-positive rates. The force-matched profiles have no equilibrium or cosmological prior. No measured galaxy velocities entered this test.
