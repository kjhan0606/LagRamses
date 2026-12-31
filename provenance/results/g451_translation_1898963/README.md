# Gas loss at fixed initial density and flow

The [two gas runs](../g451_fixed_n_1891724/README.md) share their initial perturbations and expansion history. From redshift 99 to 84.471 the mass in the original 2,015-cell comoving region changes by −0.013765 per cent under QUMOND and −0.003231 per cent under Newtonian gravity. We define the fractional change as the final mass divided by the initial mass, minus one. This region stays fixed in comoving coordinates as the gas moves.

For each periodic translation that avoids the padded refinement rectangle, we match the initial density contrast and the initial net mass inflow per unit mass in Hubble units. We express the tolerance on each variable in units of its own spatial standard deviation. The [selection table](selection.json) gives the 10th, 50th and 90th percentiles. The relative width below is the difference between the 90th and 10th percentiles divided by the absolute median of the fractional change.

| Tolerance | Translations | QUMOND width | Newtonian width |
| ---: | ---: | ---: | ---: |
| 0.10 | 612,014 | 44.4% | 13.3% |
| 0.05 (primary) | 302,137 | 42.6% | 6.56% |
| 0.01 | 56,771 | 42.7% | 1.23% |

Every matched region loses gas in both runs. When we match the opposite initial density contrast at the primary tolerance, all 349,727 regions gain gas in both runs. The [conditional changes](conditional.csv) describe a wider range in QUMOND. The two runs have the same sign at these matched locations.

These translations overlap and share the longest modes of the box. They describe spatial variation in one realization and do not estimate sampling errors across independent regions or galaxies. Conditioning on two initial scalars leaves information about surrounding density, tides, velocity gradients and shorter modes. The measured spread by itself cannot identify the external field as its cause.
