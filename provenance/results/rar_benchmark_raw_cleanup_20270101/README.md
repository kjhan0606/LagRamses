# RAR numerical validation output cleanup

On 1 January 2027 we removed three HDF5 files from completed numerical
tests in Grammar. The files occupied 50,211,946,496 allocated bytes
(46.76 GiB) in `/gpfs/kjhan/RAR_QUMOND`.

| Job | Validation | Saved measurements |
| --- | --- | --- |
| 1765335 | Group 434 QUMOND run with a doubled time step at redshift 94.52 | [Field differences](../g434_timestep_fields_1765341/fields.json), [thermal comparison](../g434_thermal_split_1765931/), and angular momentum measurements |
| 1768465 | FDM HJM evolution on the level-9 mesh to redshift 85.87 | Same-mesh comparison with the wave solution and restart diagnostics |
| 1779675 | Uniform-mesh QUMOND replay with a finer time step | Accepted-step positivity checks and endpoint diagnostics |

The [deletion ledger](removed.tsv) records the paths and SHA-256 digests
from the original run manifests. The [plan](plan.json) records the
saved diagnostics and comparison snapshots. Before removal we matched
each HDF5 file's size, inode and modification time to the recorded
GPFS inventory, checked the compact diagnostic checksums, and checked
active Slurm job arguments and dependencies. We verified that the
three paths were absent and checked the identities of 18 reference
files, including the G451 science snapshots and restart inputs. The
effective namelists, logs and compact diagnostics remain available in
the run and analysis directories.
