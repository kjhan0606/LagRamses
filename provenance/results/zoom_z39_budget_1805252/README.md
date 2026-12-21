# Duration of the next QUMOND zoom integration

The three 25 cMpc/h zooms use a flat, baryon-only background and a maximum supercomoving step of 0.0425. Grammar job 1805252 checked the integral against the four previously tabulated step counts from z = 99, and verified the first hydro update in each region. The 16-rank runs took 596.05, 396.74 and 594.10 seconds for that update in G434, G451 and G470 respectively.

| Starting at z = 39, endpoint z | Steps at the cap (continuum estimate) | Maximum mean seconds per step for 46 hours | G434 hours at first-step cost | G451 | G470 |
|---:|---:|---:|---:|---:|---:|
| 29 | 180 | 920 | 29.8 | 19.8 | 29.7 |
| 19 | 393 | 421 | 65.1 | 43.3 | 64.9 |
| 9 | 669 | 248 | 110.8 | 73.7 | 110.4 |
| 0 | 1030 | 161 | 170.5 | 113.5 | 170.0 |

Use z = 29 as the candidate next common output. Before submitting, measure the actual coarse step sizes and elapsed times over the final z = 39 segment in each model, and allow for restart and checkpoint I/O. Shorten the segment if either model exceeds its wall limit. The measured single update was at z = 99. Later mesh refinement, gravity iterations, cooling and feedback can change both the cost and the number of updates. These conditional durations exclude queueing, I/O and the partner simulation. No evolved galaxy or rotation curve enters the calculation.
