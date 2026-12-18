# Spatial test of short wavelengths generated from reversed long modes

Grammar 1779525 sampled 250 nonzero Fourier modes of the 256³ input
of 1777188 at the centres of the 64³ and 128³ cells. Each grid spans
100 comoving Mpc/h. The density and three velocity components have a
relative coefficient error below 9e−10 after writing float32 data.
The calculation checks the phase on an oblique cosine. This test
keeps long-wave amplitudes fixed and adds no new short waves.

[64³ audit](../peak_grid_long_1779564/) and [128³ audit](../peak_grid_long_1779565/)
check the two-step runs 1779549 and 1779550. Both original scheduler
jobs returned failure because the wrapper counted output_policy.txt as
a dump. No output directories were created. Revision a0a5faaa checks
directories only. It verified the inputs and examined copies of the
original logs without repeating either simulation. The timings refer to
the original runs. Both reach a = 0.01001894109 with no stars or sinks.
The maximum relative gravity residuals were 3.83e−14 and 1.47e−13.

[Reference analysis](../peak_grid_long_compare_1779562/) reproduces
the RMS of the generated density change from the archived 256³ run
in four Fourier bands. The equal-grid rows are a readback check.
They give no spatial convergence evidence by themselves. The planned
comparison uses Fourier phases at a common origin and a second estimate
after averaging finer cells over each coarse cell. The initial data
represent samples at cell centres.
