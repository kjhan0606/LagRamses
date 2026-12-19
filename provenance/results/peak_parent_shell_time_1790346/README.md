# Sensitivity of central gas concentration to time sampling

Grammar 1790346 read four archived pilot snapshots at
a = 0.020007157295234, with identical initial files within each pair.
It checked the IC files by digest, including the gas velocities.
Job 1790332 failed before analysis because the relative manifest path
resolved under the linked input directory. The corrected script uses
the absolute path to the new job directory. No parent was rerun.

| Model | Steps | l_PP | q_PP | l_PP percentile | q_PP percentile |
|---|---:|---:|---:|---:|---:|
| QUMOND | 621 | 6.92593e-6 | 4.25137e-5 | 61.89 | 94.04 |
| QUMOND | 1242 | 6.92814e-6 | 4.25136e-5 | 61.90 | 94.04 |
| ΛCDM | 56 | 0.0869220 | 0.0679305 | 99.52 | 98.05 |
| ΛCDM | 111 | 0.0869355 | 0.0679253 | 99.52 | 98.05 |

The two middle columns give the inner mean gas density contrast minus the
mean in the adjacent shell (2–4 parent cells). The order of the two sites
is unchanged for each of the three shells. Across the same 8192 random
locations the RMS change in the nearest-shell difference divided by the
finer run's RMS is 0.00245 per cent for QUMOND and 0.0347 per cent for ΛCDM.
These runs predate the revised amplitude and velocity normalization. This
tests the time step in the pilot. A test of spatial convergence or an
independent volume would require different data.

The [profile figure](profiles.pdf) uses the separate [calibrated
measurements](../peak_parent_shells_1790311/). It shows shell means of the
gas density contrast in per cent, with different vertical scales.
The first bin is the central sphere. Each subsequent bin excludes all
smaller radii. Blue denotes l_PP, orange q_PP. Both axes use the same
comoving radii. The figure does not use observed rotation speeds.

Source snapshots are identified in parents.txt. The original manifests
passed in the job directory. The artifact manifest passes here.
