# Independent check of corrected dense mock scores

Grammar 1778467 completed with exit 0:0. It verifies the complete manifests of historical dense job 1778288 and corrected replay 1778466, then checks the five per-distance-group likelihood arrays at all four endpoint integration densities. Their maximum absolute difference is zero. It independently sums the two fitted stellar-prior slices at each fixed fitted gravity model and checks all 192 corrected selection counts and median scores, including omitted-group cases.

A labeled synthetic likelihood array also checks both that an equal-prior average keeps a factor-three model contrast and that swapping the two models reverses its sign. The [corrected replay](../rar_p2_fit_dense_1778466/) is a deterministic code regression on one fixed mock library. It does not establish convergence of the 16-pair quadrature, statistical coverage, independent observational validation or discrimination between real gravity theories. No observed rotation velocities were used.

The full linked inputs remain at `/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dense_verify_1778467`. The original job manifest verifies full output; `archived.sha256` verifies this compact record.
