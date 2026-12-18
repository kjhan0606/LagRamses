# Failed 32 to 24 rank restart comparison

Grammar 1773888 restored the third checkpoint with the increased grid
capacity and reached step 1375. The solver completed. The subsequent
energy check failed. At identical printed scale factor, mass error and
fine step, the magnitudes of potential and kinetic energy were 6.8%
and 5.4% lower than the uninterrupted results. The level 11 grid count
was also lower. The 1% energy gate stays in force. Slurm cancelled the
dependent 1774077 through 1774083. No continuation uses this result.

The HDF5 reader partitions the particle dataset by file index when the
rank count changes. The binary path calls redistribute_particles_by_position
before building the particle tree. The HDF5 path skips this call. Jobs
1774119 and 1774122 test this difference with the same third checkpoint,
no changes to gravity or time stepping, and pre/post particle inventories.
The isolated patch is a diagnostic for this DMO configuration only.
