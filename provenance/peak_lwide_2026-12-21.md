# Energy balance of the ΛCDM parent at the QUMOND epoch

Job 1795166 wrote the only scheduled output at a = 0.100030916006645.
It failed the energy check. We preserved the output and the failure
marker. [Job 1798804](results/peak_l9_log_1798804/summary.json)
independently read the endpoint, checked the particle and gas inventories,
and checked all 368 limiter records. The energy residual from the printed
inventory first crossed the absolute limit of 10⁻²¹ at step 264 (starting
from zero). Its maximum magnitude was 6.39 × 10⁻²¹ in code units.
The original log cannot separate roundoff in the sum from a transport error.

[Build 1798736](results/peak_lwide_build_1798736/wide.patch) first
reproduced the original executable by relinking the same objects. The
instrumented executable accumulates binary128 rank sums of density,
momentum and energy before transport and after the first gravity kick.
It also sums the impulses and work applied to the cells. The solver
still evolves the gas in binary64. For each quantity the diagnostic
subtracts the initial total and the applied source from the final total
and divides by 256³. The [reader](tools/peak_lwide.py) combines the
eight ranks with 60 decimal digits. The absolute limits are 10⁻¹¹ for
mass, 10⁻¹⁶ for each momentum component and 10⁻²¹ for energy.

Job 1798781 stopped when four rounded minima in the stage 2 prediction
differed from the reference. This stage estimates the result of the kick
without writing the state. We require agreement to a relative tolerance
of 10⁻¹² only for this comparison of predicted minima between builds.
[Job 1798797](results/peak_lwide_gate_1798797/precision.json) measured
a maximum fractional change of 6.41 × 10⁻¹⁴. The recorded diagnostics
of the committed updates, limiter and source terms matched exactly.
The two-step maxima of the absolute energy residual were 6.77 × 10⁻²⁴
using the printed inventory and 1.43 × 10⁻²⁹ using the wide sums.
No snapshots or backups were written. This checks the start of the run
and does not certify the late steps or every cell value.

## Recovery on Grammar

Job 1798809 uses revision 6601b4aa, the verified executable, the same
initial conditions and the same namelist as 1795166. The directory is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_lwide_parent9_FCvRhcx3`.
The 256³ fixed grid has one scheduled dump at a = 0.10003091600664463,
with a 10 GiB allowance. This run has no star formation or AGN activity.
It tests the parent volume before a zoom.

| Required success | Job | Quantity |
|---|---|---|
| 1798809 | 1798821 | Gas mass growth at fixed sites |
| 1798809 | 1798822 | Comparison with linear evolution |
| 1798809 | 1798823 | Density maxima and contraction |
| 1798821 | 1798831 | Gas expansion |
| 1798823 | 1798832 | Gas angular momentum |
| 1798823 | 1798833 | Gravitational acceleration |
| 1798823 | 1798834 | Separation of density maxima |

The [pair checks](tools/peak_z9_pair.sh) require the QUMOND run 1795165
and the new ΛCDM endpoint. They reject either FAILED marker and verify
both sets of manifests. The obsolete jobs 1797790 and 1797850 depend on
cancelled job 1797725 and point to the earlier catalogue. They cannot
run successfully with that dependency. We did not alter their scripts
in the queue. The separate tracer calculation 1798056 also lost its
dependency. Its old two-step test used a different executable. Repeat
the tracer test with the new binary and audit its work sums before
releasing a tagged production run.
