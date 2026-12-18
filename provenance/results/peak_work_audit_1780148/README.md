# Time-centred work improves but fails the 28-step gas test

Grammar 1780046 reached the target epoch, then failed the pre-cooling
positivity requirement. Slurm cancelled its dependent physics comparison
1780124. Job 1780148 audited the completed logs only. No snapshot from
this trajectory is admitted to a physical comparison.

The [original 28-step run](../peak_eint_counts_1779744/) recorded
1,705,063 negative cell updates after synchronization. The corrected
run recorded 31,238 (0.00665% of all updates), despite matching the
integrated work to within 4.87e-23 in code energy over the first kick
and transport. Counts begin with one on zero-based step 9 and rise
to 6,574 on step 27. The flux-only intermediate contains 34,053 such
updates. Every post-cooling state has positive minimum energy. The
post-cooling check alone would have missed the failure.

The comparisons use the same initial files and effective namelist.
The binary also includes stage diagnostics. See probe.json for all
six stages on every step. Counts include repeat visits to a cell.
