# Localization of the HJM–wave discrepancy on the fixed AMR patch

Grammar 1766087 reanalyzed the fixed periodic patch snapshots
from [Grammar 1766056](../fdm_amr_wave_controls_1766056/). Both
base-64 histories are synchronous. The base-128 comparison
uses subcycled HJM–wave and synchronous all-wave. All
histories used the same 13 parent intervals. The new
analysis wrote no simulation dumps. Slurm reported exit 0,
the input and artifact checksums passed, and reconstructed
force differences reproduced the archived magnitudes.

The analysis deposits gas and FDM mass on a common 128³
grid. For each pair, the evolved Poisson source is the
final density difference minus the initial density
difference multiplied by the ratio of initial to final
scale factors. Applying the final-epoch Poisson operator
to the evolved source recovers the difference between
the two acceleration changes. Distances below refer to
cells of the common analysis grid.

| Quantity | Base 64³ | Base 128³ |
| --- | ---: | ---: |
| Maximum regional initial acceleration difference / reference final RMS | 1.35e-14 | 7.49e-15 |
| Volume within two cells on either side of the boundary | 1.12% | 1.12% |
| Evolved FDM squared source difference within that volume | 68.55% | 80.78% |
| Evolved FDM squared source difference within two cells on the fine side | 62.05% | 69.94% |
| Final acceleration difference RMS on the fine side / reference final RMS | 2.57% | 3.65% |

The reference acceleration is the final all-wave field
at base 128. The negligible initial force differences
show that the measured mismatch forms during evolution.
The large share of the squared FDM source difference
near the interface localizes the density discrepancy.

The force itself is nonlocal. A separate Poisson solve
for each spatial region projects the force from that
region onto the combined difference. The signed
projection measures alignment with the total and can
be negative or greater than one in the presence of
cancellation. On the fine side within four analysis
cells of the interface, the density difference from
farther inside the patch accounts for 84.1% and 70.3%
of the projected acceleration difference in the
base-64 and base-128 cases. The fine-side boundary
layer accounts for 16.1% and 28.7%, respectively.
The analysis identifies the location and contribution
of the density differences. It does not identify the
numerical operation responsible for generating them.

[Regional force projections and density profiles](boundary.json).
