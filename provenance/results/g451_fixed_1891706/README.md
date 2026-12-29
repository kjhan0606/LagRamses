# G451 fixed gas comparison at redshift 84.471

Grammar 1891706 completed the input and reference checks in 25 seconds.
The [runner](../../tools/g451_fixed_gas.sbatch) and [analysis](../../tools/g451_fixed_gas.py)
use revision `32e93fc63da11c390237aefb9085adef6a135289`. The earlier
check 1891672 stopped when reading the fully refined ancestors below
level eight. The revised reader checks all their child flags before
summing leaf cells. Neither check launched the integrator.

The preflight verified the archived QUMOND checkpoint from 1801899,
the Newtonian first step from 1802101, the common executable, gas
inputs on levels 8 to 12, stellar tables and the output policy. The
[preflight file](effective.nml) differs from the QUMOND input only by
`use_mond`. Both use the composite integrator. Newtonian mode requires
disabling sequential sink insertion. The comparison rejects any stellar
birth, sink or particle. This is a baryon-only gravity diagnostic. The
ΛCDM run includes live CDM and proceeds independently.

At step 160 the [QUMOND measurement](reference.json) uses the field at
the checkpoint clock. A subsequent update in the log falls outside the
measurement. The diagnostic weights each leaf by the mass of gas tagged
in the initial padded high-resolution mask. The density contrast uses the
cosmic baryon density. The velocity dispersion removes the mean peculiar
velocity vector. The box measurement integrates all leaves onto a common
256³ mesh. The tracer does not separately identify any one galaxy.

Grammar accepted job 1891724 at reduced priority with 16 CPUs, 16 GiB per
CPU and a 14 hour limit. The Slurm script matched the staged SHA-256 sum.
At submission the job was pending. The run will recheck the archived inputs,
free space and effective namelist at
`/gpfs/kjhan/RAR_QUMOND/runs/g451_fixed_n_1891724/effective.nml`.
The only requested dump is at step 160, estimated at 10,839,950,448
bytes. The nominal scale factor 1.1 is unreachable and periodic backups
are disabled for the duration. The [policy](policy.json) records the
preflight location. The comparison requires matching clocks and
separate solver audits. No Newtonian endpoint is claimed here.
