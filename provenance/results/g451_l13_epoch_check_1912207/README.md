# First matched L13 hydro checkpoint for G451

The first L13 integration uses the scale factor of the archived
G451 L12 pair, \(a=0.011699877790578905\), or \(z=84.470978\).
Both models start from the verified L13 reader inputs at \(z=99\)
and use the executables and runtime settings of their first-step
jobs. Each model schedules one snapshot at the common scale factor
and zero backups. The volume and the ratio of leaf and particle counts
to the measured L12 reference set the storage admission check.

The entry point is [g451_first_step.sbatch](../../tools/g451_first_step.sbatch).
In `l13_epoch` mode it takes the paired input job and both successful
L13 first-step jobs. The current sources for these prerequisites are
1912085 and 1912088–1912089 on Grammar. Select the production time limit
after measuring the first hydro steps. The job checks the effective
namelist before MPI and accepts the output only at the common scale factor.

Grammar 1912207 verified the unchanged L12 namelists, prepared the
two L13 namelists, and recovered the original mass and particle
measurements from L12 outputs 1801900 and 1801899 at the common epoch.
The [test](verify_epoch.py), [results](verification.json), and
[accounting](slurm.psv) record the setup check. The L13 integration
requires the actual first-step results.
