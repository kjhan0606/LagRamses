# QUMOND L8 counterflow validation on Grammar

Job 1756061 uses one CPU, 48 GiB and up to two hours. Runner
7b4096b1882fcbc2b702cbeaed2185d99edf6239 reuses the d8827b5 binary.
The effective file is
/gpfs/kjhan/RAR_QUMOND/runs/qumond_l8_from_1755941/l8/seed/effective.nml
with SHA256 07dbe8f9b153cafdacb08a830ad4a14607da6c5eb65f60c5e99b4c1fe778ce5f.
The fixed hierarchy adds 1000 L8 grids to the L7 experiment and raises
particle capacity to 120000. The gas inherits the same L5 initial field.
The eight synchronized steps starting at z=49 have no scheduled snapshots
or backups. Diagnostic logs and field tables remain on GPFS.

Job 1756077 runs only after 1756061 succeeds. It requests one CPU,
40 GiB and 15 minutes. Revision 2cbacee9b3c7e28452c451b7e44ddf75a5ac4fb2
checks the mass ledger and compares accelerations at steps 0, 3 and 8
with uniform 256 and 512 cubed reference meshes. The eight subvolumes
and the common acceleration normalization follow the L7 experiment.
The reference mesh change and the change in evolved source between
L7 and L8 are reported separately. These are synthetic force tests.
This record documents submission only.
