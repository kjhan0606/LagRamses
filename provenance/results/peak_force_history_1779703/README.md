# Matched early force histories with the same baryons

Grammar 1779703 read the first 80 completed updates of each model.
For each pair the gas files agree byte for byte and only use_mond
differs in the namelist. The L13 pair also used identical executables.
The script checks the expansion factor, integration time, gas mass,
absence of stars and sinks, active cell count and Poisson residuals.
The two L13 runs were live. prefixes.sha256 records each log prefix
up to the start of update 81, keyed by the label in job.sbatch.

The table gives QUMOND divided by the Newtonian baryon control.
The acceleration is the volume-weighted RMS of the full vector over
the periodic box. Energy is the total gas energy in the inventory.

| Completed updates | Redshift | L13 acceleration | Uniform acceleration | Long-only acceleration | L13 energy |
|---:|---:|---:|---:|---:|---:|
| 1 | 98.91 | 9.17570 | 9.17570 | 9.17676 | 1.01290 |
| 40 | 95.26 | 9.38489 | 9.38489 | 9.38598 | 1.65729 |
| 80 | 91.59 | 9.69399 | 9.69399 | 9.69513 | 2.62675 |

The early increase is present even when only initial wavelengths
longer than 25 comoving Mpc/h are supplied. At later times the gas
responds to each force law, so this ratio includes the subsequent
change of source. It is not a fixed-source interpolation function.
The uniform and zoom boxes share long modes. Agreement of these
volume averages gives no local force convergence guarantee inside the
small refined region. Neither branch includes a CDM halo. The LCDM
comparison requires its separate run at matched expansion factor.
