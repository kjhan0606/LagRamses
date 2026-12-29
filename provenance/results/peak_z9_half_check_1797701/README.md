# Time resolution of the 100 comoving Mpc/h QUMOND parent

Grammar job 1797701 failed the thermal check after 2,896 steps.
The output cannot establish convergence of the gas peak counts,
distances, contraction rates or tracer overlap. The shorter step
calculation supplies no measurements for the physical comparison.

The [batch script](https://github.com/kjhan0606/LagRamses/blob/d43fb470c5f1e86c12a7c6ba7ea6266b9bed6aac/provenance/tools/peak_z9_wide.sbatch)
sets the time step through RAR_QUMOND_EVOLVE_DT. In parent9_half
mode the step is 0.02125 in code units, half the value of 0.0425
in [the reference run](../peak_z9_wide_1795165/). The batch script
compares the executable and the initial grid with the reference.
The only change in the [namelist](effective.nml) is the step limit,
from 1,500 to 3,000.

The [audit](https://github.com/kjhan0606/LagRamses/blob/d43fb470c5f1e86c12a7c6ba7ea6266b9bed6aac/provenance/tools/peak_z9_audit.py)
compares the minimum internal energy on each MPI rank at stages
2 and 3 and again at stages 5 and 6. The limits are 1e-8 relative
and 1e-22 absolute in code units. A discrepancy must exceed both
limits to fail. The [record](precision.json) gives 12 discrepancies
at stages 2 and 3 and none at stages 5 and 6. In each discrepancy
the two minima occur in the same cell. The largest relative difference
is 1.54e-8 and the largest absolute difference is 2.12e-22.
The two maxima occurred at different steps.

The count of nonpositive states excludes stage 1. The flux update
before gravitational work has a negative minimum at stage 1.
All monitored complete updates have positive minima. The sums of
mass, momentum and energy in extended precision meet the balance
limits. Neither result supersedes the failed thermal check.
The two dependent jobs 1797702 and 1797726 were cancelled.

The original run directory is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_parent9_half_crUBsdBa`.
The failure marker is still present there. The archived JSON and
namelist match the run directory. The audit script has SHA-256
`430948766ae9476467faf61b4b226c18c33ecb566320c7a1c25652225c9c42ec`
both in the run and at the [recorded revision](revision.txt).
Use `sha256sum -c artifacts.sha256` to verify the four source files.
