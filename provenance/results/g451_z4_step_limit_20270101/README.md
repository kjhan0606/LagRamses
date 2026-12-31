# G451 step allowance from redshift seven to four

The [32-rank ΛCDM LLF restart](../g451_llf32_restart_1913181/)
measured a mean increment in log(a) of 0.000899 over its first
two updates. Holding that increment fixed for the interval from
a = 0.125 to 0.2 takes 524 updates. The same calculation with the
[measured QUMOND clock](../g451_z39_q_diagnosis_1913386/q_z29_budget.json)
takes 121 updates. These [estimates](clock_sensitivity.json)
test the sensitivity to the step cap. The actual late-time
rates will come from the saved redshift-7 outputs.

The planner and checkpoint verifier now allow 1,024 coarse steps
for this interval. The measured memory headroom and wall-time
checks apply before submission. Each model schedules one matched
output at a = 0.2 with zero backups. The earlier intervals
keep their existing step allowances.

The [software tests](fixtures.json) exercised both model readers,
including a synthetic ΛCDM output after 524 steps. They checked
the conditional submissions after the redshift-7 analysis and
the stellar, particle and restart checks at the paired endpoints.
The tests produced no hydrodynamic simulation outputs.
