# QUMOND solver timing and matched force samples

Grammar 1777295 checked [the eight-step trial](../peak_dual_predict_1777291/)
against [the first eight steps of the reference](../peak_dual_series_1776625/).
The trial extrapolates earlier potentials to initialize the next solve.
Both runs used the same executable, initial conditions, time increments,
mesh sizes and 16 MPI ranks. The trial supplied diagnostic samples in
place of the reference checkpoint. We exclude startup and the interval
that writes the checkpoint.

Over steps two through eight the trial used 47.53% of the reference wall
time and 37.35% of the summed iteration count. This is a 2.10-fold speedup
for these intervals. Node placement and changing nonlinear structure
can affect the runtime in longer integrations. The largest relative
change in the global RMS acceleration was 7.97 × 10⁻¹⁴. The maximum
reported trial solver residual was 9.88 × 10⁻¹⁰.

We matched 4096 sampled leaves to the stored step-eight state by level
and three-dimensional cell address. On the 1514 L14 samples the force
difference had relative L2 norm 4.43 × 10⁻⁹ and the largest relative
density difference was 6.84 × 10⁻¹³. These are the largest discrepancies
among the sampled levels. L9 has no sample and L10 has one. This test
does not bound the maximum force error across the mesh. It also does
not test reloading the potential history from a checkpoint.
