# Newtonian baryons at q_PP after restarting from step 8

Grammar 1791909 read the [calibrated checkpoint](../peak_qpp_early_n_1790597/)
using its original executable. The restart preserved Hilbert ownership
with 16 ranks. The MOND force flag was off. All publication records in
both runs show zero iterations for the phantom-density solve. The
comparison covers one interval of 0.0425 in supercomoving time and
47,607,589 leaves. No new dump or backup was written.

The relative change in the volume RMS acceleration compared with the
uninterrupted calculation was −1.84 × 10⁻¹³ after loading and
+2.51 × 10⁻¹⁴ after the overlapping interval. The largest normalized
difference in the inventory records was 1.17 × 10⁻¹⁰. The largest
reported solver residual was 9.21 × 10⁻¹⁰ or less. A small difference
in the RMS does not bound the local error or the cumulative error at
step 320. The trajectory must still pass the step-160 checks.

The original directory is `/gpfs/kjhan/RAR_QUMOND/runs/peak_n_restart_9iOneJPp`.
Verify the compact files with `sha256sum --strict -c artifacts.sha256`.
The input and log manifests refer to files on Grammar.
