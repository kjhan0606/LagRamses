# Gas velocities at common positions in Group 451

QUMOND has [no local density maxima in the registered volume](../g451_local_gas_1924435/measured/)
at redshift 39. To remove the requirement of a local peak we measured
the velocity field in both simulations at all 8,226,318 centres with
complete coverage. The two spheres extend two and four level-12
cells from each centre. They contain 33 and 257 cells, respectively.

[Grammar job 1924463](account-39.psv) used the fixed aperture centres
from the [peak search](../g451_local_gas_1924435/) throughout.
We subtract the mass weighted mean peculiar velocity and measure
distances from the specified grid point. With asymmetric gas this
rate differs from the logarithmic growth rate of the rms radius about
the gas centre of mass. The two rates need separate denominators.

| Sample | ΛCDM | Baryon-only QUMOND |
| --- | ---: | ---: |
| Slower expansion than the background at both radii | 4,447,434 | 0 |
| Faster expansion than the background at both radii | 3,399,044 | 8,226,318 |
| Contraction at either radius | 0 | 0 |
| Minimum rate in units of H at the smaller radius | 0.26631 | 1.00979 |
| Minimum rate in units of H at the larger radius | 0.40764 | 1.00979 |

At the [1,864 ΛCDM peak positions](matched.json.gz), the QUMOND gas
expanded faster than the background at both radii. The ΛCDM gas
expanded more slowly at both radii in 1,620 cases. The apertures
overlap and the positions represent one region selected in ΛCDM.

The [checks](flow.json) include the peaks, rate extrema and a systematic
sample of positions. Direct sums and the independent moment calculation
agree within 1.4 × 10⁻¹⁵. The input and output manifests passed verification
under `/gpfs/kjhan/RAR_QUMOND/analysis/g451_volume_flow_1924463`.
The two stored snapshots were unchanged. The input and parent manifests
refer to the original working directory. The complete result manifest
is verifiable locally with `sha256sum --strict -c artifacts.sha256`.
