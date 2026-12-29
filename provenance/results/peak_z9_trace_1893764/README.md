# First gravity update in the QUMOND parent

## Why record the operands

The [earlier audit](../peak_z9_diagnose_1893459/) found 12 discrepancies
between a predicted and a stored thermal minimum in 1797701. The
differences all occurred during the first gravity update. Two scalar
minima alone cannot establish the origin of the differences.

Build 1893705 reproduced the executable of build 1795150 by relinking
its objects before adding [output to the diagnostic routine](../peak_z9_operands_1893705/trace.diff).
The two expressions for the gravitational work and the gas update
are unchanged. The first trace records the step size, acceleration,
old gas density and momentum, conserved variables after transport, and
the predicted state at the minimum. The second records the stored
state at the minimum. Each trace includes the step, MPI rank and cell.

The [comparison](../../tools/peak_z9_trace.py) reads the printed values
as binary64 and converts each to an exact rational. With h = g dt / 2
and old density ρ and momentum p, the reference adds ρh to the
transported momentum and h·p + ρ|h|²/2 to the transported energy.
It subtracts the kinetic energy using the post-transport density.
We separately measure the error in the recorded thermal minimum
for each conserved state. A synthetic cold cell tests whether a single
binary64 spacing in total energy can exceed both thermal tolerances.

## Two steps

Grammar job 1893764 completed in 64 s. The effective namelist matched
1797687. Both steps used dt = 0.02125. All 32 rank-step pairs selected
the same cell before and after the update. Both logged minima matched
the earlier values in each pair. The stored total energy was the
nearest binary64 value to the exact result for every sample. The
largest absolute errors in units of the spacing at the reference
energy were 0.4664 for the stored energy and 0.8919 for the prediction.
The corresponding maximum absolute errors in thermal energy computed
from the conserved states were 2.92 × 10⁻²⁸ and 4.37 × 10⁻²⁸ in code units.

The original [energy audit](../../tools/peak_z9_audit.py) passed.
The thermal minima were positive. The maximum relative residual of
the gravitational field was 6.18 × 10⁻¹³. Each MPI rank had 131,072
level-8 grids and the calculation used 16 ranks. Peak memory per task
was 1,972,304 KiB. No snapshots or backups were produced. The check
covers the first two steps only and tests no late discrepancy.

## Diagnostic replay 1893802

Grammar received a separate lower-priority job with 16 tasks, 6 GiB
per task and a 36-hour limit. The previous run took 17 h 14 min.
The source revision for both the gate and replay is
0e96085f6b21a3179d54646c2fa9743acb68772b. The replay input is

`/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_trace_replay_V0dyXo7a/effective.nml`

SHA256 b49cb68a0da7595a8c4736877ffea02b5df1e8f8af065c03a466558654c37558

Only the stopping and output controls differ from the failed input.
The run starts at z = 99 and stops after 2,896 steps near z = 9.
It uses the same 256³ baryon-only QUMOND gas and expansion history
in the periodic 100 h⁻¹ Mpc parent. Cooling, heating, metals and
stellar prescriptions match the earlier calculation. Sinks, AGN,
dust and radiation transport remain disabled. The parent test
requires zero stars. No resolved galaxy is expected on this mesh.

Both inputs use noutput = 1 in the new trace jobs, with aout = 1.1,
tout = 10¹⁰⁰ and foutput = fbackup = 10⁹. No snapshot or backup is
scheduled. Logs and executable have a 2 GiB allowance. The filesystem
reported 36 TiB free when staging the runs.

Inspect rounding.json, precision.json, audit.status, the Slurm state,
and the original log hashes together. A nonzero result from the original
audit propagates to Slurm even if the diagnostic analysis succeeds.
The replay produces no production acceptance marker. Only rank steps
with identical recorded cell numbers and thermal minima directly
reproduce the earlier discrepancies. Agreement would not prove
bitwise equality of the entire trajectory. Do not promote 1797701
or claim time convergence from this replay alone.
