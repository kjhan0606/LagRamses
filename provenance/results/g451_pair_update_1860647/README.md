# Group 451 measurements from one pair of outputs

Grammar job 1860647 analysed only [output 00003 in each zoom](snapshots.txt)
at redshift 58.8322. The job used one CPU for 93 seconds. The
[report](report.json) and [measurements](measurements.json) occupy
45,928 bytes in total. The analysis reads the original checkpoints
without copying the HDF5 files or writing new snapshots.

The first attempt, 1860643, stopped when the in-memory AMR level
numbers and the JSON keys had different types. Revision d3f1432db
converts integer level numbers to strings before checking the count
at each level. The rerun reproduced the [gas masses and peak locations](../g451_region_history_1860287/),
[star formation cuts](../g451_birth_conditions_1860574/),
[ring measurements](../g451_centre_rings_1860326/), and
[radial velocities on spheres](../g451_radial_flow_1860365/).
Neither output contains stars or sinks. All 36 rings at the latest
epoch have a mean azimuthal speed below both the rms radial speed
and the azimuthal velocity dispersion.

## Integration time after output 00003

We read cumulative wall times through the last saved step. QUMOND
performed one more update after writing the checkpoint. We excluded
the extra update. For each model we measured the mean cost over
the last four and twelve complete intervals.

| Model | Seconds per update over 4 and 12 intervals | Hours to the next pair near z = 49 | Cumulative hours to z = 39 |
| --- | ---: | ---: | ---: |
| ΛCDM | 221.4, 219.3 | 12.30, 12.18 | 27.55, 27.29 |
| QUMOND | 417.4, 428.0 | 16.35, 16.76 | 34.66, 35.54 |

QUMOND needs 141 more updates to step 621. The next ΛCDM output
uses the measured expansion factor from step 621. We approximated
the target by 0.02 for the forecast. We extrapolated the ΛCDM
rate in log scale factor, omitting the final shortened increment
when estimating the step size. For the fixed redshift of 39 we
integrated the QUMOND background clock and used the measured wall
time per unit of supercomoving time. The two windows measure
sensitivity to recent performance. Queue delays, changes in the
mesh and smaller future time steps can all extend the schedule.
The two jobs near redshift 49 must run in sequence. The two jobs
at redshift 39 can run concurrently once the first pair succeeds.

The [batch file](job.sbatch) accepts a revision and one stage.
The replay used `extend`. The stages `step621` and `z39` require
both completed outputs from the corresponding pair and verify
the original job identifiers, hashes, epochs and executable versions.
Only the replay has run. The reader does not submit jobs.
