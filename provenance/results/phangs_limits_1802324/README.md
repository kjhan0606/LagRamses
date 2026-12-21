# Can a narrower beam add a second PHANGS galaxy to the matched-acceleration sample?

Across the 80 archived PHANGS annular profiles, we minimize the larger of the two absolute differences in log baryonic acceleration in each four-radius configuration. We keep the original outer-disc cuts, the two-kpc minimum radial separation within each pair, and at least two beam widths between adjacent projected radii. Each row of [the table](limits.csv) identifies the best quartet for that galaxy and beam. A zero beam removes the angular-resolution cut on the tabulated 0.5 kpc annuli. All four combinations of softening and outer-disc truncation enter the maximum.

For nominal masses the coefficients of stars, atomic gas and molecular gas are fixed at unity. In the mass-box calculation we minimize the worst discrepancy over the adopted component mass ranges. We evaluate their eight corners. With positive radial acceleration, the bounds on each ratio are linear inequalities in the mass coefficients. The same quartet must meet both inequalities throughout the box. The nominal and worst-case optima can use different quartets. These assumptions describe a planning calculation on azimuthally averaged photometry.

| Circular beam (arcsec) | Galaxies with eligible radii | Eligible quartets | Best nominal mismatch (dex) | Second galaxy, nominal (dex) | Best worst-case mismatch (dex) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| No beam cut | 18 | 17,946 | NGC 2566, 0.01648 | NGC 2997, 0.04365 | NGC 2566, 0.03102 |
| 3 | 15 | 5,430 | NGC 2566, 0.01648 | NGC 2997, 0.04365 | NGC 2566, 0.04759 |
| 6 | 9 | 801 | NGC 2566, 0.04258 | NGC 2997, 0.08261 | NGC 2566, 0.06625 |

On these profiles, angular resolution alone cannot deliver two galaxies at the original 0.03 dex nominal tolerance. Even with no beam cut, every galaxy except NGC 2566 has a nominal minimum above that tolerance. At 3 arcsec the best worst-case mismatch exceeds the tolerance by 0.01759 dex. The previously measured [stellar resolution and molecular-gas coverage](../ngc2566_co_1802261/) further limit NGC 2566. The calculation neither changes the tolerance nor establishes a preference for a gravity law. New profiles with better radial sampling or radial coverage would require a new evaluation.

Grammar job 1802324 reproduces the per-galaxy counts and pass totals of both archived searches at [6 arcsec](../phangs_rings_1800866/) and [without a beam cut](../phangs_rings_1802256/). It read no rotation velocities. Input checksums correspond to the files extracted by job.sbatch from the stated Git revision.
