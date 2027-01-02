# Where G451 spends time in the QUMOND solve

The [production timer](production_timer.txt) attributes 87.1 per cent
of the time to particles during the run to redshift 29. The label also
covers gravity. In the source for build peak_morton_1793072,
amr_step.jaehyun.f90 starts that timer at line 1330 and calls the
evolution, regrid and stellar endpoints at lines 1338–1340. The
QUMOND reader for 1913546 uses the same [objects](production.sha256).
Lines 411–418 of poisson_commons.f90 exclude GPU builds and require
synchronous steps for this scheme. Simply turning on subcycling
would stop this integration.

## Independent solver clocks at redshift 39

Grammar job 1927896 read the [four replay logs](../g451_z39_remap_1921579/measured/)
from job 1921579. Each arm advances three updates. We omit the restart
and first update. The [analysis](measure.py) checks the order of
publications and splits the remaining four linear solves per update
into two pairs. The first pair updates gravity during evolution. The
second pair updates gravity after the mesh changes. Ahead of this
second pair, the trial transfers the potential estimate to the new mesh.

| Method and order | Step (s) | Evolution solves (s) | Regrid solves (s) | Preconditioning within both pairs (s) |
|---|---:|---:|---:|---:|
| Control first | 123.51 | 38.02 | 55.32 | 81.22 |
| Trial second | 88.72 | 21.27 | 35.73 | 49.63 |
| Trial first | 89.34 | 21.46 | 36.94 | 51.05 |
| Control second | 121.43 | 36.66 | 54.83 | 79.76 |

The step column gives elapsed time. The other columns average the
internal timers over 64 ranks and two steps. Preconditioning includes
the base correction and projection. It overlaps the two solver columns.
The rank averages cannot identify critical-path wait time.

The trial reduces the mean iteration count per update from 29 to 15
during evolution and from 44 to 27.5 after regridding. Both pairs
contribute to the speedup. Regridding still accounts for the larger
share of solver time. This test covers gas before stars and uses a
different build from production. The [redshift 29 replay](../g451_q29_remap_1924418/)
tests the production reader. Job 1927899 will repeat the timing
analysis after that replay succeeds. Production settings are unchanged.
