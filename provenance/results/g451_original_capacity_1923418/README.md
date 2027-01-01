# Original G451 restart tests on Grammar

Job 1923418 ran six small hydrodynamic calculations from revision
`a380f62c9f0c3a56c3be4e717e57d99147873045`. All six steps exited
successfully. The strict comparison stopped when it found different
numbers in the black hole accretion log for the Lambda CDM pair.
The original [failure](strict_error.txt) stands. These short tests
cannot establish performance or accuracy for a production zoom.

[Job 1923442](check.sbatch) reads the existing snapshots and compares
the two output states within each model. It requires exact equality
of the HDF5 values and attributes. It records differences in six
floating point columns of the Lambda CDM accretion log, with an upper
bound of 1e-12 on each relative difference. All other event entries
must match exactly in order on each rank. The follow-up test diagnoses
the original failure. It does not change the production acceptance rule.

## Conditions for removing the test files

[Job 1923456](cleanup.sbatch) depends on successful completion of
1923442. The six [named files](snapshots.sha256) occupied 272,875,520
allocated bytes before removal. None appears in the 832 protected
paths checked by [the input audit](protected.json). The original
parent snapshot, the production restarts and all run logs stay in place.
Reproducing other fields after removal requires rerunning the tests.

The working directory is
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_original_capacity_1923418`.
The report is written to `checked/report.json`. Only a completed
`removed.tsv` with six entries and the `CLEANED` marker confirms
removal. Until then, exclude these bytes from the
[verified storage total](../rar_storage_audit_20270102/).
