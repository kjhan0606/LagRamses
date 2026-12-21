# Comparing the spherical and ellipsoidal zooms at fixed coordinates

The [original plan](peak_ellipsoid_plan_2026-12-21.md) refers to
the first submissions. In the coverage check, the name for the
particle displacement hid the MUSIC coordinate shift inside the
function that reads the 50 parent positions. This would cause an
unbound local variable error. Revision e11ce221 separates the
variables. The Python symbol table now resolves the shift globally.
The following Grammar jobs replace the three pending submissions
without changing the running IC generation job 1800336.

| Cancelled before start | Replacement | Requires success of | Task |
|---|---|---|---|
| 1800350 | 1800633 | 1800336 | Verify source coverage, particle displacements and CIC support |
| 1800374 | 1800634 | 1800633 | Stage gas composition and integrate the disjoint leaf volumes |
| 1800500 | 1800635 | 1800633 | Measure gas density and velocity changes at the original positions |

All three require the same revision. The generation job checks
that the two models use identical noise in the new geometry. The
[shift measurement](tools/peak_ellipsoid_shift.py) uses 8,993,080
common cells to test for changes relative to the spherical geometry.
We report the mean change separately from the rms of the centred
change. For velocities the latter uses the vector norm.

For the [force comparison](tools/peak_ellipsoid_overlap.py), first
reproduce the [spherical result](peak_ellipsoid_force_2026-12-21.md)
from the samples. Undo each MUSIC shift in units of 64 L14 cells.
Use integer cell indices and periodic wrapping to match all 140,544
cells, including the order of the eight siblings in each group.
Keep the spherical distance bands fixed when comparing the two
runs. Compare the central seven parent cells separately. Report the
50 traced parent cells only for the expanded geometry.

For each gravity field and each signed difference, remove either
the mean vector in the band or the mean vector per group of eight.
Compute the rms and cosine between the two realizations. Divide
the rms change by the original rms. This measures sensitivity to
the entire change in the zoom. It includes changes to the mass
distribution both inside and outside the old volume. Even perfect
agreement of the overlapping gas would leave the exterior field
and the ΛCDM particle sampling to check. The calculation cannot
by itself measure the numerical error at an AMR boundary.
