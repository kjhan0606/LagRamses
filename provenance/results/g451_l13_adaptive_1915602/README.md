# G451 continuation from redshift four

The paired G451 L13 analysis can now continue to redshifts 3, 2, 1
and 0 when the prior output lacks comparable stellar-frame rotation.
At each science output, the existing decision uses the common radial
coverage and the lower bound of one million finest CDM particles inside
the selected stellar-centred spherical overdensity radius.

If the measured timing predicts that the next science output exceeds
the Grammar time or step budget, both runs use the same earlier scale
factor. The planner re-estimates the remaining interval from the next
completed pair. This can repeat until the requested epoch fits. Each
interval saves one native snapshot per model and zero backups. The
planner checks space and per-rank memory before each submission. At
redshift zero the paired analysis records whether the comparison
criteria have been met.

Fifteen tests passed for the matched timing, restart ancestry, present
epoch, and projected rotation. The new regression test starts with a
present-epoch interval that requires several allocations and exercises
repeated intermediate outputs until both planned namelists reach
`aout=1`. It uses fixture timing and does not evolve the cosmological
initial conditions.

Grammar planner 1915602 pins the tested revision and waits for both
first common output jobs, 1915476 and 1915477. It replaces pending
planner 1915574. The original simulation jobs, first-epoch report
1915482, and resolution comparison 1915481 are registered independently.
The [accounting records](slurm.psv) show the state after the replacement.
