# Calibrated hydro zoom at the first step

Grammar 1781302 checked the L8–14 initial fields and flux ledgers from
1781289 (LCDM) and 1781290 (baryons with QUMOND). Both first steps reached
a = 0.01000222816632185. The maximum scaled accounting error was
1.36e-15 for LCDM and 1.25e-15 for QUMOND. These are bookkeeping checks.
The mesh populations and code mass units differ.

## Scheduled comparison

Revision a3e547d3. Grammar 1782152 depends on 1782088 and 1782153 depends
on 1782152. Both were released after inspecting their staged configurations.
The run directories under /gpfs/kjhan/RAR_QUMOND/runs are
peak_dual_series_1782152 and peak_zoom_lepoch_1782153.
The effective.nml hashes in that order are
3a9fe0ac97d05c50fe6896d6b8278fbad14bedbcb88e2134c8ec53efc158d9eb and
b7dd016eea66f0c0ce2f73b5267b264b3ea97aad75260deab3ae6d16293ce9d6.
The planned step-8 QUMOND and matched LCDM snapshots at
a = 0.01007596192292711 require an estimated 28–38 GiB combined.
No backup is scheduled. Free space at submission was 164 TiB.

Compare vector differences across 1, 4 and 16 cells on shared tagged L14
segments at three distances from the edge of L14 coverage. A velocity
difference includes the initial velocity field. Neither measurement isolates
the effect of changing gravity alone. This early epoch cannot test a disc RAR.
