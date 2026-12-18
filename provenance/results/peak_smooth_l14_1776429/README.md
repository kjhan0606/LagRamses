# L14 first step with an eighth-degree Chebyshev smoother

Grammar 1776429 used the experimental build of the 18-variable solver
on the same compact zoom as 1775939. Both ran on 16 ranks. The launch
time fell from 3432 to 1269 seconds, including initialization. The
Poisson timer fell from 2363 to 785 seconds. The three force RMS values
changed by less than 4.2e-13 in relative terms. The relative residuals
remained below 1e-9. No stars or sinks formed. The job wrote no dumps.

Each iteration now uses eight leaf corrections. The iteration ratio
therefore overstates the measured speedup. This single pair of timings
does not measure sustained throughput. The comparison uses global norms
and cannot demonstrate local convergence of an evolved disc.
