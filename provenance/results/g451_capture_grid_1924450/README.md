# Native QUMOND capture and HDF5 grid counts

[Job 1921491](../g451_capture_audit_1924416/) saved different values of
`header/ngrid_current` in the continuous and restarted runs. The earlier
writer passed each MPI rank's allocator counter to the same HDF5
attribute. The counter can reflect the previous restart or mesh
compaction. It can also include copies of neighbouring grids.
The [HDF5 reader](../../../patch/lagRamses/restore_hdf5.f90) reconstructs
the allocator separately. It reads the owned octs per level and rank
from the AMR datasets.

The [writer](../../../patch/lagRamses/backup_hdf5.f90) now sums the
owned octs over all levels at output and broadcasts the sum from MPI
rank zero. The scalar in the shared header follows the convention in
[the repartitioning code](../../tools/g451_repack.py). The global count
is the sum over all ranks and levels in the AMR datasets. No change
to the allocator or HDF5 reader is required.

The [new comparison](../../tools/g451_capture_restart.py) checks every
attribute and validates the scalar against the stored oct counts in
all four new files. The [earlier particle comparison](../g451_capture_rows_1924429/)
identified a permutation of the rows. We match stars by ID and cloud
members by unique mutual nearest neighbours with the same ID. We check
integer fields exactly and apply the original scaled tolerance of
10⁻⁶ to floating-point differences. The default comparison by row
remains available. The old failure stands.

Grammar job 1924450 uses the [same five input files](differences.tsv).
Among the five rebuilt Fortran units only the writer differs. The
[staged tests](staged-tests.txt) passed before submission. The [output
policy](output_policy.txt) covers the four small snapshots. The job
requests four MPI tasks, 4 GiB each and 12 minutes with a TCP fabric.
The script matched the spooled copy. The [arguments](arguments.txt)
pin the source and isolated run directory. The job leaves all G451 zoom
binaries and their capture policy unchanged. The diagnostic concerns
numerical capture within the adopted radius. It cannot resolve black
hole coalescence.
