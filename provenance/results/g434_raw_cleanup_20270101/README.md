# Group 434 test snapshot cleanup

On 1 January 2027 we removed two ΛCDM HDF5 snapshots at
\(z=65.5823\) that failed the gas internal-energy checks.
The [deletion ledger](removed.tsv) records 49,647,665,152 allocated
bytes (46.24 GiB), the paths and the previously measured digests.

- Job 1767882 finished and wrote an endpoint with positive internal
  energy. A later audit found [78 reports of negative internal energy
  on level 8](../g434_verified_epoch_1791873/thermal.json) during the run.
- Job 1792588 used a Courant factor of 0.2 and
  [failed the thermal check](../g434_thermal_1792588/result.json).
  Job [1793781](../g434_work_match_1793781/) repeated the integration
  with a Courant factor of 0.1 and passed the monitored internal-energy
  checks. Its HDF5 snapshot and the matched QUMOND snapshot remain
  available.

The [plan](plan.json) records both file identities, the saved
diagnostics and the reference snapshots checked after deletion.
No active Grammar job or submission record referred to the two
rejected runs during the queue check. The archived
`analysis/g434_verified_epoch_1791873/lcdm.h5` link records the path of
the first removed snapshot. The original inputs, headers, logs and
compact diagnostics remain available. Reprocessing either rejected
trajectory's full fields requires regenerating its snapshot.
