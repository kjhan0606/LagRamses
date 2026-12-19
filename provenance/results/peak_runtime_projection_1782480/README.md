# Paper IV zoom runtime at 09:05 KST on 19 December 2026

Grammar 1782480 sampled four live rank-zero logs on GPFS. All four prefix
lengths and SHA-256 values in summary.json were checked again against the
growing logs. The 540 intervals in steps.tsv have matching start and end
records, contiguous clocks, increasing scale factors and dtau = 0.0425.
The iteration columns sum all publications within each timed interval.
The particles timer includes qumond_evolution_end in amr_step.jaehyun.f90,
so its share cannot isolate particle work.

| Grammar job | Completed intervals | First seconds | Subsequent median seconds | Hours left at median |
| --- | ---: | ---: | ---: | ---: |
| 1777535 QUMOND restart at step 8 | 115 | 1283.91 | 260.92 | 2.75 |
| 1778799 Newtonian baryon control | 45 | 612.15 | 277.28 | 8.93 |
| 1781089 uniform reference to z=49 | 378 | 25.85 | 20.78 | 1.40 |
| 1782177 calibrated QUMOND | 2 | 1211.90 | 247.67 | 0.48 |

These estimates count the current partial interval in full and omit final
I/O and checks. Only one post-initialization measurement exists for 1782177.
The matched Lambda CDM job 1782345 was pending on 1782177 at sampling.
No relative cost of Lambda CDM can be inferred from the Newtonian control.

## Planning the next segment

At the pilot median, a 153-step restart costs about 11.4 h including the
first interval. The 22 h limit allows about 513 s per subsequent step
before I/O. Reassess after the first calibrated restart, especially if the
iteration count rises or the common timestep falls below its cap.

For a flat baryon plus Lambda background, integrate
da / [a^(3/2) sqrt(Omega_m + Omega_Lambda a^3) dtau] from a=0.01.
The integrated cap-only clock agrees with the logged start time within
0.1 step and predicts the 621 steps of the uniform z=49 target. At fixed
pilot cost the 1809 steps to z=0 take 5.46 days on 16 ranks for one branch.

For sensitivity, start a constant physical effective wave speed at z=3.
Use the sum of absolute velocity components plus three sound speeds in
hydro/courant_fine.f90. The weak-gravity CFL estimate is 0.4 times the L14
cell width divided by the code speed a V / 10000 for a 100 Mpc/h box.
With V of 100 and 200 km/s the estimates rise to 2617 and 3549 steps
(7.90 and 10.72 days). These scenarios omit additional gravity, particle
and sink limits, evolving refinement, feedback, changing solver costs,
restarts and queue delays. They give no completion date for galaxy formation.
