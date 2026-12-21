# Initial baryon and CDM velocities in the Group 451 zoom

Group 451 is a halo selected by mass from the parent simulation. At redshift 99, 2,015 traced parent cells contain 8,253,440 level-12 cells. We read the two GRAFIC velocity fields at identical coordinates and gave each fine cell equal weight. After subtracting the mean velocity of each species over the trace, the three-dimensional rms velocity is 10.079 km/s for baryons and 10.498 km/s for CDM. The rms of the difference between the two centered fields is 0.420 km/s. The vector correlation is 0.999995. After subtracting the means separately inside each parent cell, the rms difference falls to 0.067 km/s. Both measurements describe the initial conditions of the LCDM run.

Grammar job 1802001 used the validated LCDM output of IC job 1801685. The QUMOND writer was running separately. The two density transfer functions and their gas velocities are compared by a separate job after both writers finish. The 8.25 million values are gas cells sampled before evolution and do not count particles in a formed galaxy.

The job directory is `/gpfs/kjhan/RAR_QUMOND/analysis/g451_trace_ic_species_1802001`. The recorded revision supplies the two Python files and the batch script listed in the original artifact manifest. The selected fields and the upstream inputs have separate checksum manifests.
