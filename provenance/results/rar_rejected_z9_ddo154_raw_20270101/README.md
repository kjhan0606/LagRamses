# Removal of rejected RAR validation snapshots

On 1 January 2027 we removed four HDF5 files from rejected numerical
tests in `/gpfs/kjhan/RAR_QUMOND/runs`. They occupied 16,364,027,904
bytes (15.24 GiB).

| Grammar job | Validation | Saved assessment |
| --- | --- | --- |
| 1790857 | QUMOND parent at redshift 9 | [Energy budget](../peak_z9_budget_1797637/) |
| 1795166 | ΛCDM parent at the same epoch | [Energy budget](../peak_l9_log_1798804/) |
| 1797701 | Half-step QUMOND parent | [Thermal and contraction diagnostics](../peak_z9_diagnose_1893459/) |
| 1767114_1 (job 1767116) | DDO 154 QUMOND HLLC test | [Localization of the energy failure](../ddo154_live_energy_localization_1768386/) |

The successful ΛCDM and QUMOND parent outputs and the
[DDO 154 LLF control](../ddo154_live_llf_gate_1768415/) remain available.
The successful QUMOND parent used the original time step. Its result
does not validate the rejected half-step run.

We matched each file's inode, size, and modification time to the
27 December inventory. The [queue check](queue_check.json) found no
references in active Grammar or Syntax submissions. The
[deletion ledger](removed.tsv) identifies the exact files. The
[post-removal check](verified.json) confirmed all four paths were absent
and verified eight protected snapshots, including G451 restart inputs
and its two writer fixtures. It also checked the hashes of 16 saved
diagnostics, namelists, headers, and error logs. Analyses that read the
deleted fields require new test outputs.
