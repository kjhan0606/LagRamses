# G451 ΛCDM at redshift 24

Grammar job 1927798 evolved the [redshift 29 output](../g451_z29_l_1923828/)
from step 1340 to 1567. The 32 MPI ranks ran on five nodes. The allocation
lasted 18,120 seconds, including initialization, output and verification.
The snapshot at a = 0.04 occupies 17,143,688,992 bytes.

The peak hydrogen number density in tagged gas rose from 0.04474 to
0.23697 cm⁻³. The peak can move between outputs. This ratio does not
measure the compression of a single gas element. The full volume contains
51,043,042 dark matter particles. Both the HDF5 census and the text header
give zero stars and zero sinks. The birth ledger records no new stars.
A stellar rotation curve cannot yet be measured. Gas rotation requires
a separate kinematic analysis.

Run `python3 -IsB verify.py` and `sha256sum --strict -c bundle.sha256`
from this folder to verify the compact records. The original writer
verified the snapshot on Grammar. This bundle omits the HDF5 data and
rank logs and records their checksums. The [input file](effective.nml)
specifies one scheduled output and no backups.
