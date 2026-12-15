# Six-stage energy audit after the Group 434 replay

Grammar 1755863 depends on [1755500](launch.md) through afterany.
A negative state rejects the parent batch even when its trace is
complete. The child requires the expected job and runner, TRACE_SAVED
and consistent raw and input checksums. A missing or incomplete trace
prevents analysis. An audit success grants no permission to restart
production. The output directory is
/gpfs/kjhan/RAR_QUMOND/analysis/g434_trace_audit_1755863.

The [parser](../../tools/g434_trace_audit.py) at b3f1740 checks all
eight rank counts, leaf identities, six consecutive phases, finite
states and total minus kinetic energy. Grammar 1755858 passed its
synthetic test using the four previously reported rank minima and
counts and rejected an intentionally duplicated phase. The test
simulates a negative auxiliary branch and cannot identify the
cause of the original failure.

Inspect summary.json before interpreting cells.csv. The replay
comparison tests counts and rounded minima for the L8 post-kick
reports. Original positions are unavailable. Agreement cannot
identify individual original cells. Only leaves selected by a
nonpositive value at commit, kick or cooling are recorded.

* Compare auxiliary energy at entry and after pressure work. The
  phase 3 minus phase 2 difference isolates the recorded pressure
  work update. Entry already includes fluxes.
* At phase 3 set_uold compares conserved internal energy with the
  truncation threshold. A low value selects the auxiliary energy.
  Check commit_consistent and inspect near-threshold cases manually.
* Compare commit and kick to assess changes in internal energy
  during synchronization. The final difference includes restriction
  and cooling. A later positive value does not clear a prior failure.
* Mask and position are recorded at the last phase. No source or
  energy correction is applied by this audit.
