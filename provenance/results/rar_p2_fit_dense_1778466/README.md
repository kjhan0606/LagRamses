# Corrected dense mock scoring replay

Grammar 1778466 completed with exit 0:0 in 7 min 18 s, from revision 393128b6. This reproduces the six-galaxy conditional mock experiment at 2, 4, 8 and 16 endpoint pairs using the corrected reduction of the fitted stellar-prior axis. It verifies the 2- and 4-pair group likelihoods against the previously archived arrays and compares the resulting scores with a separate, explicit model-slice reduction. The output manifests passed. No observed rotation velocities were used.

The historical selection rates from job 1778288 were invalid because that code compared the fitted stellar-prior axis. The corrected 16-pair values and the exploratory calibration are documented in [the prior axis audit](../rar_p2_axis_audit_1778429/). The present replay uses the same mock library and seed; it does not constitute an independent scientific validation or demonstrate observational discrimination. Grammar job 1778467 checks all 192 scores and the likelihood arrays for all five distance groups after this job.

The full output, including `library.npz` and `group_logs.npz`, remains at `/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_fit_dense_1778466`. The job manifest covers the full output; `archived.sha256` verifies the compact files here.
