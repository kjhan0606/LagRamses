# Compact LCDM coarsening at z = 99

Grammar 1778185 uses L8–13 of the [compact L14 setup](../peak_pilot_l14_1775743_l/).
The L13 mask covers the same 3,764,250 marked L13 cells as the gas-only
runs and exactly eight marked children per parent. The L12 refinement
region extends beyond the parents of this mask. The truncated IC
requires explicit nesting and an exact child check in place of the
usual assumption of eight marked children per marked L12 cell.

Across the marked region, relative L2 differences between L13 fields
and the unweighted means of L14 octets are at most 2.71e−8 for the gas
contrast, gas and CDM velocities and CDM displacements. This test
does not imply equality of the deposited mass after displacement.

The predicted buffered tree has 21,468,336 CDM particles, including
4,278,128 with the finest mass. Each particle in the finest class
is eight times as massive as at L14. We use the same gravitational
solver and a refinement mass cut of twice that class mass. Resolution
sensitivity in LCDM therefore includes both particle and mesh effects.
There is no measured particle count for a final bound galaxy here.
