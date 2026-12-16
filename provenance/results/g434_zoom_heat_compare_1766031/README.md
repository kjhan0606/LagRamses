# Cooling epoch on the Group 434 QUMOND zoom mesh

Grammar array 1766025 and comparison 1766031 completed with exit 0.
All runs restarted from the same step-24 checkpoint at redshift 94.5215
and ended at redshift 94.1528. Each evolved 72,006,460 AMR leaves
without regridding, forming stars or forming sinks. The integration
used a single supercomoving step of 0.170 or two steps of 0.085.
Both cooling updates integrated the FRW proper-time interval.
The midpoint mode evaluated the cooling table and physical rate
conversion at the supercomoving midpoint. The endpoint mode
evaluated both at the end of the step. The jobs wrote diagnostics
and linked to the read-only restart. They wrote no new snapshots.

| Cooling epoch | ln(E_coarse/E_fine) | Radiative energy, coarse minus fine (code units) | Relative change in force RMS |
| --- | ---: | ---: | ---: |
| Endpoint | 1.50860e-5 | 4.32875e-16 | -6.69043e-7 |
| Midpoint | -1.20545e-7 | -1.16436e-17 | -6.69043e-7 |

The midpoint reduces the absolute paired total-energy difference
by a factor of 125 in the logarithm and the absolute paired
difference in accumulated radiative energy by a factor of 37.2.
A small non-radiative difference partly cancels the midpoint
radiative difference. The field RMS is the same to relative
roundoff between cooling methods at fixed timestep. At the
finer step the midpoint changes the final total energy by
-1.50622e-5 in log units relative to endpoint cooling. The
measured reduction is a short-interval timestep sensitivity.
No exact reference or time-convergence order follows from two
step sizes. The test is before reionization and reports global
quantities. Local thermal structure and late-time physics still
need separate tests.

The Slurm comparison validated the source hashes. The archived
summary and thermal ledgers independently regenerate comparison.json
with compare.py.
