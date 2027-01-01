# Gas rotation and star formation in the G451 QUMOND output at redshift 29

The [redshift 39 measurements](../g451_pair_update_1923299/) place
the maximum hydrogen density in tracer-rich gas outside the original
2,015 parent cells. The choice of centre can change a velocity profile.
We therefore measure the gas at the new peak and at the previous
comoving position of the peak. The comparison also covers peaks in
the original 2,015 cells and in the 175 cells common to all five
selections. We locate the three maxima from the evolved hydrogen
density. Only the first search requires more than half the gas mass
in a cell to come from the tracer.

At each distinct position we measure the instantaneous bulk velocity
and angular momentum of the gas within 2 proper kpc. The angular
momentum sets the plane separately at each position. The old centre
holds the position fixed in comoving coordinates. The gas and plane
can both change. Peak offsets do not measure motion of a gas parcel.
For each resolved axis the [analysis](../../tools/g451_q29_kinematics.py)
samples 64 azimuths per ring at 0.25, 0.5, 1, 2, 4 and 8 proper kpc.
We add H(a) R to the mean radial velocity and preserve the radial
variance. On consecutive rings the mean azimuthal velocity must keep
the same sign and exceed both the proper radial rms and the azimuthal
dispersion in magnitude. We exclude rings crossing the central cell
and radii smaller than twice the largest sampled cell width. An
unresolved spin gives no measured radial interval.

A second process checks the star formation criteria in tracer-rich
cells with the density conversion used by the production routine.
We report the active stellar count, cumulative births and sink count
from the entire file separately from the number of eligible cells.
Neither a birth elsewhere in the box nor streaming about a gas peak
establishes a stellar disc or a galaxy RAR.

## Execution

[Grammar job 1924009](registration.txt) depends only on the success
of [QUMOND writer 1913546](../g451_q29_advance_1913546/). The job
reads one checkpoint and compact reference tables. It requests two
CPUs, 4 GiB and 15 minutes and produces no simulation snapshots or
backups. The [seven isolated tests](isolated.txt) include a separate
worker, a periodic boundary, incomplete rings, an unresolved spin
and an HDF5 catalogue with different active and cumulative star counts.
The Slurm copy matched [the pinned revision](revision.txt) byte for byte.

At [registration](queue.psv) the writer was running. The [live sample](live.json)
shows no stellar particles or sinks at step 913. The [preflight](preflight.txt)
gives a scheduler estimate for a test submission. The accepted analysis
had no assigned start time. No redshift 29 result was available.
The result path after success is
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_q29_kinematics_1924009/kinematics.json`.
The existing paired controller 1923829 waits on writers 1923828 and
1913546. Its restart and follow-up dependencies are unchanged.
