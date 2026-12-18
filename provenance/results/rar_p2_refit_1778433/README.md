# Corrected two-model mock scoring replay

Grammar 1778433 completed in 48 s with exit 0:0. It replays the archived input library from job 1774049 using source revision 18f2d032. The five per-group likelihood arrays reproduce the archived arrays to absolute tolerance 1e-9, while `scores.csv` now averages the fitted stellar-prior axis and compares the fitted gravity-model axis. The earlier score rates used the wrong axis and are invalid; see the [independent axis audit](../rar_p2_axis_audit_1778429/).

Grammar 1778434 independently reduces the likelihood arrays with explicit prior slices and reproduces all corrected 2- and 4-pair choice counts. The corrected scores are conditional mock experiments, not an observational measurement. The full job manifest covers `library.npz` and `group_logs.npz` at `/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_refit_1778433`; `archived.sha256` covers the compact files copied here.
