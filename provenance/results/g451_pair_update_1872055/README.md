# Group 451 at redshift 58.832

Grammar job 1872055 used one CPU for 105 seconds. We reanalysed
the third [pair of snapshots](snapshots.txt) to check the measurements
for Paper IV. The simulation times did not advance.

We compared the gas mass in each of the 2,015 initial cells with the
[measurements at redshift 71.082](../g451_region_history_1860287/).
The gas mass increased in 1,155 cells in ΛCDM and in none in QUMOND.
The total mass in the selected volume rose by 0.582% in ΛCDM and fell
by 0.122% in QUMOND. Gas can flow through the boundaries of the
selected comoving cells. The counts describe one target.

The [report](report.json) and [measurements](measurements.json)
reproduce the earlier results for stellar births, density peaks,
gas velocities on 36 rings and radial motion through spheres.
Neither model formed stars. The mean azimuthal speed on each ring
fell below both the rms radial speed and the azimuthal velocity
dispersion. We also reproduced the [bulk velocities, rms speeds
and energy diagnostic](../g451_energy_audit_1871985/).

The compressed [cell table](sample.csv.gz) records the parent ID
and the gas mass per cell in each zoom. We divide by the mass a
cell would contain at the cosmic mean baryon density. All cell
values matched the previous archive exactly. The comparison at the
next epoch requires only the new pair of snapshots and the earlier
tables. The batch script copies no raw fields.

The [batch file](job.sbatch) takes a revision and a stage. We ran
the replay with `extend`. The stage `step621` checks the QUMOND log
prefix through step 493 against the earlier archive. At `z39`, pass
the job ID of the verified `step621` analysis as the third argument
after committing the corresponding table. Once a model has formed
stars or sinks, the gas energy check for the earlier phase no longer
applies. The mass, star formation and velocity measurements continue.
