# Pre-cooling checks for queued LCDM comparisons

On 2026-12-19, the queued L13 and L14 LCDM zoom jobs 1779078 and
1779077 still used an older pinned runner that did not reject recorded
negative internal energy before cooling. The separately submitted
log audits 1780239 and 1780238 depend on those jobs, respectively.
The queued matched comparison 1779099 was updated to depend on both
audits. Its original parent dependencies are transitive through the
audits. A failed audit must prevent the matched comparison from running.

The older Group 434 LCDM job 1778717 also used a pinned runner without
that gate. Job 1780260 was submitted with `afterok:1778717` and an
invalid-dependency cancellation policy. The existing Group 434 pair
comparison 1778718 was updated to depend on `afterok:1780260`. The
new audit uses the combined MPI log and checks its recorded hash,
parent marker and diagnostic label before looking for negative-energy
alerts. It does not create a simulation snapshot. The binary reused by
1778717 contains the `godunov+sync` label. An earlier run using the
same output format, 1767882, contains such alerts. The audit itself has
not run because its parent is pending.

A clear alert log only means that no negative state was recorded at the
instrumented Godunov/synchronization checks. It does not establish
positivity at other stages, AMR convergence or a physically valid zoom.
None of these dependency changes modifies the submitted simulations or
replaces the separately needed conservative hydro correction.
