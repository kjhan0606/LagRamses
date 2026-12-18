# Provisional QUMOND parent continuation to z about 19

Grammar job 1778870 completed with exit code 0 and wrote the
`QUMOND_SPLIT_OLD_WORK_Z19_PROVISIONAL_VERIFIED` marker. It restarted
checkpoint 1767929 at a = 0.0450788697 and continued from coarse step
810 to 861, crossing a = 0.05 at a = 0.0500695355 (z about 18.9722).
The earlier 40-step replay 1769238 had tested this same update across
the interval where the original and slope-9 continuations failed; see
[the failure record](../g434_parent_z21_sonic_failure_1778805/).

The output audit found all 816 expected rank-step receipts, no reported
negative flux or split internal energy, and a minimum split thermal
quantity of 1.38e-11 in code units. Its measured maximum relative gas
mass change across the audited continuation was 9.99e-15; the maximum
reported field-solver relative residual was 7.34e-13. These are run
checks, not a demonstration of total energy conservation. The run used
first-order LLF, fixed 256-cubed parent cells, cooling and enrichment;
no stars or sinks formed. The target HDF5 data file is about 3.4 GiB;
one of the diagnostic snapshot files is included in this Git archive.
The effective namelist and output policy are copied here. The full
snapshot, rank logs and their output hashes remain under
`/gpfs/kjhan/RAR_QUMOND/runs/qumond_split_old_work_target_1778870/`.

The calculation uses a phenomenological baryon-only QUMOND cosmology,
GR-based initial transfer functions and an experimental old-state
source-work update. It is a provisional uniform-grid parent, not a
validated restart or a self-consistent relativistic MOND model, a zoomed
or formed galaxy, an AMR convergence result, or a Lambda-CDM comparison.
The fixed-grid density-peak and original-mask measurements in
`summary.json` are exploratory Eulerian diagnostics: they are not a
Lagrangian trace and cannot by themselves define a zoom target.
Independent numerical and target-selection checks remain necessary.

`artifacts.sha256` is the original run manifest and includes paths not
copied here. `archived.sha256` covers the compact files in this folder.
