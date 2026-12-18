> **Correction, 2026-12-19:** The original two-model scoring code marginalized the model axis and then compared the stellar-prior axis. All QUMOND-versus-NFW selection rates and thresholds in this historical record are invalid. The generated spectral likelihood arrays remain available for recomputation with the corrected model axis. The endpoint recovery diagnostics are separate from the mislabeled selection statistic.

# Paired mock decisions versus endpoint integration density

Grammar 1778350 completed with exit 0:0. It verified the [dense-fit inputs](../rar_p2_fit_dense_1778288/) and uses the five likelihood arrays to reconstruct decisions for the same 768 mock surveys in each scenario. It also checks the reconstructed choices against `scores.csv`. The original complete inputs and output remain in `/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dense_summary_1778350`; the NPZ and input CSVs are omitted from this compact copy. `archived.sha256` verifies the copied files, whereas `artifacts.sha256` is the job's full output manifest.

Among original gravity-model mocks, changing 4 to 8 endpoint pairs changes 27–39 of 768 decisions across the two stellar prescriptions and true models. Changing 8 to 16 changes 10–30 of 768 (1.30–3.91%). The samples are nested, not independently scrambled replicates, so this does not establish a numerical error distribution or convergence at 16 pairs.

For straight-curve controls, 58–98 of 768 surveys per input scenario select QUMOND at 16 pairs. The straight controls have no true QUMOND or NFW label: their source label identifies the input trend library. The preference for NFW-like shapes in these controls remains, so the larger sample size does not establish an unbiased gravity classifier. The observed velocities remain blind.
