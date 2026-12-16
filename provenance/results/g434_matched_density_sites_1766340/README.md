# Fixed-initial-condition control for the Group 434 density sites

Grammar job 1766340 completed in 2 minutes 21 seconds with exit 0.
It reuses the redshift 94.52 LCDM and QUMOND checkpoints in
the previous density-site comparison and adds the Newtonian
baryon-only checkpoint from job 1765503. The last two calculations
share gas initial conditions, baryon-only expansion and a 0.085
supercomoving step. We average cell mass on the common 256 cubed
mesh and use the same 15,116 cells of the original refinement mask.
All input and artifact checksums passed. No new dumps were written.

| Diagnostic in the common mask | LCDM versus QUMOND | Baryon-only Newton versus QUMOND |
| --- | ---: | ---: |
| Pearson coefficient of baryon density contrasts | -0.23182 | 0.93057 |
| RMS contrast difference | 0.0548245 | 0.0000332343 |
| Peak separation in physical kpc | 35.82 | 7.435 |
| Common cells out of 152 highest-density positions per model | 0 | 128 |

The fixed-initial-condition RMS is 0.06062 percent of the
cross-history RMS. At the initial epoch the cross-history RMS
was already 0.0517241 and the high-density sites did not overlap.
The amplitude comparison concerns coarse Eulerian gas density at
one pre-collapse epoch. The small density range in the QUMOND
arm allows appreciable rank or peak shifts even for small absolute
density changes. The result does not isolate a unique additive
decomposition of transfer and background effects. It does not
bound the gravity response of a later nonlinear galaxy.
