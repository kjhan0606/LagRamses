# The initial acceleration ratio depends on the baryon perturbations

Grammar 1780100 checked two pairs of initial gravity solves at z = 99.
Each pair uses a common executable, 70 identical IC files, and identical
namelists except for use_mond. Only the initial publication is used,
before the hydrodynamic trajectories diverge. The two pairs have
different executable hashes, slopes and output schedules. The additional
QUMOND solve 1776485 repeats the original source with the second build.
Its volume RMS agrees with the first build to 3.4e-13 in relative terms.
This cross-check only tests QUMOND on that source.

| Initial gas perturbations | Newtonian RMS | QUMOND RMS | QUMOND / Newtonian |
|---|---:|---:|---:|
| Original baryon-only seed | 6.79219e-8 | 6.22944e-7 | 9.17148 |
| Baryon fields from LCDM | 5.20940e-7 | 1.88918e-6 | 3.62649 |

Values are in code units on the same baryon-only background and
47,607,589-leaf mesh. The [exchange](../peak_cross_gas_ic_1779185/)
increases the Newtonian RMS by 7.670 and the QUMOND RMS by 3.033.
The amplification ratio falls to 39.54% of the original value even
though the absolute acceleration increases under both laws.

The fields differ in spatial structure and amplitude. This is a ratio of
box RMS values, not a pointwise force law, an observed RAR, or a
comparison with live CDM. The original seed does not follow from a
relativistic MOND transfer calculation. Report the seed choice separately
from the gravity law and test local accelerations before interpreting a
difference in the zoom region.
