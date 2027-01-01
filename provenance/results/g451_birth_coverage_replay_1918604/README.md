# Star formation criteria in the G451 zoom volume

The paired L13 analysis now counts gas by density, temperature, and
available mass for one stellar birth event before applying the tracer
and refinement cuts. It separates gas inside the 2,015 fixed comoving
cells of the original Group 451 region from gas elsewhere in the box.
Each part is also split by the one-half tracer threshold. The counts
use the stellar mass per event recorded by the initial grid and the
gas properties of leaf cells at the output time. The measurement
uses the existing pass over the checkpoint.

Grammar job 1918604 replayed the analysis on seven verified L12
snapshots over redshifts 84.47 to 48.98. It reproduced the four
regional censuses and all the peak densities and birth counts in the
[archived comparison](../g451_sf_coverage_1884299/). Across 352,128,763
records from these saved outputs, zero leaves exceeded the density
threshold for star formation. The density maximum in each snapshot
lay between 0.502 and 0.962 per cent of its threshold. The same gas can contribute to
more than one snapshot. The counts describe the computed meshes at
the saved times.

The job read the original native files without evolving the gas.
It created no snapshots or backups. The input archive and raw
checkpoint digests were checked before the replay. An earlier
attempt, 1918568, stopped at input staging because the tracer files
are stored on GPFS. Revision c956459bf reads the archived files
from that location and verifies them against the Git manifest.
Four scoped tests passed, including a birth condition
fixture at the two levels around the birth cutoff.

Grammar planner 1918618 activates this measurement in the paired
L13 analyses from the redshift-49 reference onward. The five
resolution and first-RAR registrars point to the new planner.
Their dependencies on the earlier L12 controls were preserved.
The replay does not enter the Slurm dependencies of the simulation
writers. The [replacement record](replacement.psv) lists the spooled
scripts, job IDs, and dependencies verified before release.
