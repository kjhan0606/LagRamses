# Removal of two rejected RAR simulation snapshots

On 1 January 2027 we removed two HDF5 files from the RAR calculation
directory. The files occupied 24,789,139,456 bytes (23.09 GiB).

- G451 ΛCDM job 1804895 wrote a redshift 39 snapshot. The batch rejected
  the run after 1,178 reports of negative internal energy on level 8.
  The [failure analysis](../g451_z39_validation_1910324/) and the
  [measured diagnostics](../g451_z39_q_diagnosis_1913386/) document
  the rejected calculation. The [ΛCDM rerun](../g451_llf32_restart_1913181/)
  starts from the verified checkpoint near redshift 49. The paired
  analysis uses the accepted QUMOND output and the new ΛCDM result.
- The older short uniform-grid DMO preflight 1269303 required a level-9
  multigrid step marker. The code used the direct FFTW solver at that
  level. The preflight stopped at the log check, before the particle
  audit. The revised test 1269314 verified the FFTW marker and completed
  the particle audit. Its audit survived the
  [December cleanup](../../rar_raw_20261227_1859245/).

The [removal ledger](removed.tsv) lists the two paths and their allocated
sizes. We checked the active Grammar jobs and the submitted arguments
for the RAR jobs. The [verification](verified.json) confirms both files
are absent and that the three G451 checkpoint files and the DMO reference
checkpoint match their recorded file identities. Twenty evidence files,
including the original logs and namelists, passed the checksum check.
Reprocessing the rejected fields requires repeating the corresponding run.

The filesystem copy of this record is in
<code>/gpfs/kjhan/RAR_QUMOND/audits/rar_rejected_snapshots_20270101_1804895_1269303</code>.
