# Does the refinement criterion affect births with the zoom thresholds?

Grammar 1791347 used the [small periodic box](../peak_birth_release_1791341/)
at z = 49, now with the star formation parameters of the q_PP zoom.
The efficiency per free-fall time was 0.01. Gas must exceed both
1 hydrogen nucleus per cubic centimetre and 200 times the cosmic mean.
The initial mass scale and gas distribution belong to the small test.
Each run took 40 equal steps of 0.01. Both reached a = 0.02025365478161477.
The clocks and the initial rms force match. No dumps or backups were written.

| Quantity | Ordinary refinement | L6 parents exempt from cooling restriction |
|---|---:|---:|
| Highest level occupied | 6 | 7 |
| Stellar particles | 0 | 57 |
| Black hole seeds | 0 | 0 |
| Final stellar mass in box units | 0 | 0.0001731911 |
| Maximum mass discrepancy in box units | 0 | 1.33e−15 |

Only nlevel_collapse changes between the two runs. The live case had
four stellar particles after step two. Every recorded birth took place
at L7. The gas debit agreed with the stellar mass for every event.
Across 12 regrids the largest normalized inventory change was below
3e−16. The maximum relative field residual was below 1e−9.

The minimum birth level is L7 with source widths of two L7 cells.
In the 100 Mpc/h zoom with ICs to L14 the analogous exemption through
parent L21 would require nlevel_collapse = 7. This removes a timing
restriction. It leaves the local mass, temperature and tracer criteria
unchanged. The [estimated density thresholds](../peak_qpp_cost_1791268/)
still make direct extrapolation of the number of particles inappropriate.
The test used LLF and slope_type = 9. The q_PP first step uses HLLC and
minmod. Neither a resolved black hole nor a galaxy rotation curve follows
from this test.
