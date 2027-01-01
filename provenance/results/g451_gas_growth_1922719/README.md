# Gas mass in the G451 comoving volume at the first output

The original level-12 zooms give opposite changes in the gas mass
inside the same 2,015 comoving cells from redshift 99 to 84.471.
We recovered both [fractional changes](reference.json) using the
[initial density contrasts](../g451_trace_ic_models_1802002/report.json)
and the [evolved densities](../g451_region_history_1860287/region_history.json).
The changes agree with the per-cell mass sums to within 1e-12 in absolute
fraction. The first output also agrees with the [archived reread](../g451_ic_resolution_1913906_1913926/replay.json).

| Original zoom | Initial density / cosmic mean | Final density / cosmic mean | Gas mass change |
| --- | ---: | ---: | ---: |
| ΛCDM | 1.015674 | 1.019184 | +0.34563% |
| Baryon-only QUMOND | 0.999808 | 0.999670 | −0.013765% |

For a fixed comoving volume, the factors of expansion cancel in the
ratio of gas masses. We divide the final mean density in cosmic units
by one plus the mean initial baryon density contrast for each run and
subtract one. The sum includes all gas in the selected cells. The
passive scalar also marks a buffer outside the cells and serves a
different purpose.

## Test with common initial fields

The [analysis](../../tools/g451_gas_growth.py) compares the original
level-12 run with the truncated hierarchy at level 12 and then
compares the truncated hierarchy with the full level-13 run.
The first difference measures sensitivity to the change of inputs
at fixed starting level. The second measures sensitivity to adding
one initial level. Both grids can refine during evolution.
A negative QUMOND minus ΛCDM difference can arise even if both
regions gain gas. We therefore check the two signs separately.

Grammar accepted [job 1922719](job.psv) on 2 January 2027 KST.
The [batch script](../../tools/g451_gas_growth.sbatch) reads compact
tables after [1922108](../g451_trace_pair_1922108/) measures the
initial fields and 1915730 verifies the four evolved snapshots.
The job requests one CPU and 1 GiB for five minutes. No new
snapshots or backups are requested. The output will be
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_gas_growth_1922719/growth.json`.
Check the completion marker and both checksum lists before use.

The [checks](checks.log) matched the translated parent coordinates
and the recorded density file digests for all four inputs. The
[tests](tests.log) include a sign reversal, unequal initial means,
a repeated snapshot, and the onset of star formation.
The two new resolutions await the actual outputs. A single volume
at two resolutions cannot establish convergence of rotation curves.
Initial perturbations and expansion histories also differ between
models, precluding attribution to the force law alone.
