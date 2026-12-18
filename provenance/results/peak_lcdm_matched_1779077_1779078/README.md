# Planned matched-epoch Lambda-CDM early-evolution comparison

The user prioritized Paper IV on 19 December 2026. The following
Grammar jobs were submitted after a duplicate check. They wait for the
existing QUMOND run and verified synchronization. None has completed at
submission time.

| Job | Purpose | Request | Dependency |
| --- | --- | --- | --- |
| 1779077 | Lambda-CDM L14 initial-condition segment | 8 CPU, 256 GiB, 12 h | verified L14 epoch 1778577 |
| 1779078 | Lambda-CDM L13 initial-condition segment | 8 CPU, 160 GiB, 6 h | verified L13 epoch 1778772 |
| 1779099 | Lambda-CDM force at common proper radii | 1 CPU, 12 GiB, 30 min | both Lambda-CDM segments |
| 1779100 | Lambda-CDM versus QUMOND early vector comparison | 1 CPU, 1 GiB, 5 min | 1779099 and QUMOND analysis 1778797 |

The L14 and L13 segments use source revision
`7e8d32de1e924e748059bda0c411b086d9a19696`. The analysis jobs use
`b6e05d900e0911bfdb293b2b940bd9a574228fdc`. The target epoch is not
known until QUMOND 1777535 finishes and both sync checks succeed. The
new runner copies the verified candidate to a new run directory and
the existing segment runner compares the actual `effective.nml` with
the baseline before execution. The intended actual input paths are
`/gpfs/kjhan/RAR_QUMOND/runs/peak_zoom_lepoch_1779077/effective.nml`
and `/gpfs/kjhan/RAR_QUMOND/runs/peak_cut13_lcdm_1779078/effective.nml`.
Neither file exists before its job starts.

Both segments start from z=99 ICs. Each requests one target snapshot,
`noutput=1` and the synchronized `aout`, with `tout=1e100` and
`foutput=fbackup=1000000000`. No periodic outputs or backups are
intended. The corresponding earlier L14 and L13 HDF5 files were
16,494,924,632 and 7,058,569,952 bytes. Those are estimates, not bounds,
for the later outputs. The run budgets are respectively 40 and 24 GiB;
the wrapper requires at least 64 GiB free at start. The filesystem had
about 165 TiB available at submission. The analysis jobs write compact
tables and vector files, not simulation snapshots. A failed predecessor
prevents the dependent job from running.

The intended inputs use Lambda-CDM gas and live CDM, cooling, metal
handling and the listed sink/AGN options. The actual verified namelists
and output policies in the future run directories are authoritative.
The initial QUMOND comparison is baryon-only with a phenomenological
background and GR-derived transfers. Matching epoch and phases does not
isolate the gravity law when the matter, background and transfer
functions differ. The comparison measures spatial-window accelerations
at an early density peak. It is not a galaxy rotation curve, an RAR
measurement, a demonstrated zoom target, or convergence at the radii of
a formed galaxy.
