# QUMOND restart at step eight

Grammar 1777277 restored the [L14 checkpoint](../peak_dual_series_1776625/)
with the original Hilbert ownership on 16 ranks. The code restored
the expansion and proper-time clocks, advanced by 0.0425 code time units
and produced no new snapshot. The job took 22 min 26 s including file
checks and rebuilding the gravitational solution.

Against the continuous calculation the relative change in RMS force
was −1.33 × 10⁻¹⁵ at restart and −4.44 × 10⁻¹⁶ after the step. The
maximum relative solver residual was 9.52 × 10⁻¹⁰. The largest relative
difference in the global inventories was 5.06 × 10⁻¹¹ or less with the
normalization floor of 10⁻¹⁸. This test compares synchronized global
quantities and level inventories. Individual cells can differ. The
[initial-guess comparison](../peak_dual_speed_1777295/) tested sampled
vectors in a separate run that started at z = 99.

Job 1777535 combines the restart and potential extrapolation for the
first extended segment. Its step-160 output needs its own checks.
