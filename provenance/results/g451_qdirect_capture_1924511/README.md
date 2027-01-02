# QUMOND capture during a restart with the G451 production reader

The [earlier test](../g451_capture_grid_1924450/measured/) used a different
HDF5 reader and a different treatment of stellar birth during the gas step.
For [job 1924511](job.txt) we started from the executable that advances
G451 from redshift 39 to 29. The [script](job.sbatch)
checks the [original binary](original.sha256) against the one in job 1913546.
It rebuilds five objects in an isolated directory. The [source checksums](../../tools/g451_qdirect_capture.sha256)
cover the reader, writer, Poisson module, QUMOND evolution and sink routines.

All four calculations read the [same checkpoint](../g451_q_transition_1919507/snapshots.sha256)
from the periodic gas test at step 4. This box contains 33 stars and two
black holes. Its tracer width, refinement levels and star formation efficiency
differ from those of the production zoom. The [three controls](control.nml)
use the original executable, the replacement with capture disabled and the
replacement with capture enabled. Each runs to step 8. We require equality
of every dataset, including the full signed particle IDs, and of the birth,
accretion and feedback diagnostics. The updated writer must count the mesh
on rank zero correctly. Only the run with capture enabled may also change
the source flag from 127 to 255.

The [fourth calculation](forced.nml) widens the capture radius and drops
the relative velocity criterion. It tests the order of feedback, capture
and evaluation of the gravitational field at step 4. The [checks](../../tools/g451_qdirect_capture.py)
require the 33 original stars to survive and the new output to contain
one black hole and 41 stars. This experiment cannot establish the physical
frequency of black hole mergers or the epoch of galaxy formation.

The [Slurm request](preflight.json) uses four CPUs and 16 GiB for up to
12 minutes. The [output schedule](output_policy.txt) allows four small
snapshots and no backups. The spooled script matched the pinned revision
and the [twelve tests](tests.txt) passed at staging. No production
executable, input or dependency changed.

## First comparison

The [first job](failure.txt) failed the strict row comparison after all
four runs. With capture disabled, [all 250 datasets](guarded-comparison.json)
were identical. With capture enabled, [15 particle fields and four sink
fields](promoted-comparison.json) changed. The comparison counted 827
different IDs at the same row positions among 4,283 entries. It did not
test whether those differences were a permutation. The largest difference
among the sink fields was 1.40 × 10⁻¹⁵ or less when scaled by the peak
of each field. The gravity and gas datasets agreed.

The code discarded the sampling clouds before deciding whether two
black holes belonged to one group. The [repeat](../g451_qdirect_capture_1924531/)
applies the same grouping algorithm before the tree changes. It uses
the original equality checks and also verifies the group counts. The
checksums in artifacts.sha256 and snapshots.sha256 refer to the original
run directory on Grammar. The local bundle covers the compact records.
