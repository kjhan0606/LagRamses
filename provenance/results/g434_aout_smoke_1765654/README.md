# QUMOND restart stop and snapshot at the first aout crossing

Grammar job 1765654 reused the four-rank active-cap fixture from
1765604. The snapshot at coarse step 4 has aexp = 0.020025196737753.
The effective namelist requests aout = 0.020025296737753 with
noutput = 1, tout = 1e100 and foutput = fbackup = 1e9. The run
made one synchronized update and terminated normally. It wrote
one HDF5 snapshot at step 5 with aexp = 0.020031496033950 and
no backups. The final scale factor exceeds the requested value
because the registered timestep reaches the first endpoint
beyond the threshold.

The earlier execution 1765643 stopped during startup because
the isolated directory changed the relative paths to the
fixture's stellar tables. Correcting those paths allowed the
same inputs, binary and output policy to pass.

[Endpoint](endpoint.json) · [Effective namelist](effective.nml) · [Exact submission](job.sbatch)
