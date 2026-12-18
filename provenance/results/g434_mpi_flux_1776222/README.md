# Composite gas flux test on Grammar, job 1776222

The isolated build combines the Group 434 driver with the source changes listed in build_source.txt. The optional RAR_QUMOND_NET_FLUX switch was enabled. Each comparison uses 1 and 4 MPI ranks on 1,016 leaves at levels 3–5, starting at z=49. The test covers the initial state and 32 steps.

Both gravity laws preserve zero density spread and zero force for uniform moving gas. A density offset between ranks generates a force even when each rank starts locally uniform. Across all six comparisons, the largest absolute density difference was 4.45e-16 or less. The largest force component difference divided by peak force was below 1.09e-9.

This test extends the [serial experiment](../g434_net_flux_1776152_1776180_1776196/). It covers fixed gas grids only. It does not establish convergence for a live zoom with particles, feedback or refinement.
