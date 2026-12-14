# Paired gravity and cooling test at redshift 49

[Grammar job 1747147](slurm_accounting.txt) ran revision
[1c16c4d](revision.txt) in 198 seconds including compilation. All four
integrations passed. The periodic baryon-only box used 1,016 fixed leaves
at levels 3 to 5, one CPU and the same perturbation for both gravity
laws. The nominal and half steps were 0.02 and 0.01 in supercomoving
units. The [four effective namelists](effective_namelist_paths.txt) used
inaccessible output times and produced no full dumps or backups.
Raw tables and logs remain in
`/gpfs/kjhan/RAR_QUMOND/runs/qumond_cosmo_step_1747147`.
Both input and result hashes were checked on Grammar. The copied
namelists and [summary](summary.json) also match those manifests.

Each run advanced by 0.232741 Myr of proper time. The largest individual
interval discrepancy relative to independent Friedmann integration was
0.09014 per cent. The maximum relative gas mass drift was 1.11e-15.
All 12,192 thermal updates cooled the gas. No net heating was sampled.
The age conversion used the stellar module but the box contained only
gas. This checks the clock convention without testing stellar returns.

For each step size define D as the final QUMOND field minus the Newtonian
baryon field at the same scale factor. We report the volume-weighted L2
norm of the change in D divided by the finer norm of D. The cosine tests
whether the two signed difference fields point in the same direction.

| Field | Relative change in D | Cosine |
| --- | ---: | ---: |
| Acceleration | 1.003e-6 | >0.999999 |
| Peculiar velocity | 1.279e-6 | >0.999999 |
| Gas density | 0.006911 | 0.999976 |
| Internal energy density | 0.104734 | 0.999691 |

The [earlier three cases](../qumond_cosmo_cooling_1607453/README.md)
could only compare the QUMOND timestep shift to the force-law gap.
The fourth case shows that much of the density and energy change with
step size is common to both calculations. Internal energy remains the
most timestep-sensitive difference. Two step sizes do not establish
convergence order, and differences can cancel shared errors. This test
does not measure a galaxy RAR or compare with a dark matter halo.
