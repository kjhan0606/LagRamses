# Baryon-only Newtonian control at the original time step

On 2 January 2027 at 03:39 KST we removed [one snapshot](removed.tsv)
from [Grammar job 1773038](../peak_parent_nepoch_1773038/). It occupied
3,629,318,144 allocated bytes (3.38 GiB). This record supersedes the
earlier statement that the HDF5 file is available. The logs, input
fields, settings and header remain. The run would need to be repeated
for new field measurements or a full replay of the archived checks.

The snapshot recorded the first crossing of a = 0.020 in a uniform
Newtonian gas box without CDM. Its SHA-256 digest matched the manifests
for the [energy check](../peak_parent_energy_1773599/) and the
[gas spectra](../peak_parent_spectra_1773947/). The
[comparison at matched times](../peak_parent_stepcheck_1773903/)
used earlier steps. The [run with half the time step](../peak_parent_nepoch_1773595/)
remains available. It crossed the target at a different time.

We checked [both queues](queues.json) and 91 submitted RAR scripts.
The [checks after removal](verified.json) covered 832 protected G451
paths, five checkpoints, 209 initial condition files, nine restart
test snapshots and six DDO 154 first steps. DDO 154 launch scripts
verify those first steps before starting the longer integrations.
We left all jobs unchanged. The [plan](plan.json) and scripts are in
`/gpfs/kjhan/RAR_QUMOND/audits/rar_nepoch_1773038_pLvfroNH`.
