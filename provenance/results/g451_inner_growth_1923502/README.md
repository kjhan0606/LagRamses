# Gas growth in G451 at matched initial density

The [collisionless ΛCDM parent](../zoom_inner_origins_1804608/)
selects the region in both zooms. At redshift zero we traced particles
within 20.87 proper kpc of each of five estimates of the halo centre.
All five selections share 175 initial cells. In ΛCDM the gas in the
175 cells began 7.13% above the cosmic mean density at redshift 99.
The other 1,792 cells outside the union of all five selections began
only 0.93% above the mean. We asked whether the inner cells gained
more gas than comparable cells elsewhere in the same region.

## Gas mass from redshift 99 to 48.982

We compared an inner cell with a control cell in each simulation.
We used the same pairs of locations in both simulations. The main
comparison requires similar initial gas densities within **each**
cosmology. In each model the difference between partners must fall
within 0.05 times the spatial standard deviation across all 2,015
cells. We translated both samples by the [displacement of the gas
centroid](../g451_translated_mass_1923404/) in each model. Each
percentage gives the change in total gas mass relative to the
initial sum for the same set of cells.

| Selection | Cells | ΛCDM | QUMOND |
| --- | ---: | ---: | ---: |
| All inner cells | 175 | +9.659% | −0.4123% |
| All eligible controls | 1,792 | +1.025% | −0.4224% |
| Paired inner cells | 111 | +6.371% | −0.4129% |
| Paired controls | 111 | +5.907% | −0.4134% |
| Inner cells without a partner | 64 | +15.058% | −0.4113% |

The paired samples began 4.970% and 4.957% above the cosmic mean
in ΛCDM. Gas growth differed by 0.464 percentage points between
the two samples. Keeping the same cells fixed in comoving coordinates
gave a larger difference of 1.414 percentage points. In QUMOND both
measurements gave a difference of about 0.0005 percentage points.

The 64 unpaired cells began 10.88% above the mean in ΛCDM and
gained the most gas as a group. The comparison therefore misses
a substantial part of the excess in the full inner sample.
A difference measured in the 111 pairs cannot quantify the fraction
of the full excess caused by initial density. Gas crosses the
boundaries of the translated cells. Initial velocities, the CDM
density field, and the local environment remain uncontrolled. The
two cosmologies also differ in expansion history and matter content.
One region selected in ΛCDM cannot isolate a change in the force law.

## Sensitivity to selection

The [assignment](../../tools/g451_inner_growth.py) maximises the
number of pairs without reusing a control. Among assignments of equal
size we minimise the sum of squared differences in standardised initial
density. No later gas measurement enters the cost. The analysis is
exploratory because we had already measured the gas masses at redshift
48.982. Wider tolerances change the cells under comparison.

| Limit in standard deviations | Pairs | ΛCDM inner minus control (percentage points) | QUMOND inner minus control (percentage points) |
| ---: | ---: | ---: | ---: |
| 0.05 | 111 | +0.464 | +0.00051 |
| 0.10 | 148 | +0.436 | −0.00032 |
| 0.20 | 161 | +0.575 | +0.00006 |

For the five individual choices of centre the ΛCDM difference
ranges from 0.312 to 0.490 percentage points at the narrowest
tolerance. Matching on ΛCDM density alone gives 159 pairs in the
intersection and a difference of 0.724 percentage points in ΛCDM.
The [summary](summary.txt) lists all 36 comparisons. The samples
overlap and give no independent estimate of statistical significance.

## Reproduction

[Grammar job 1923502](slurm.psv) read three archived tables and
wrote no simulation outputs. The [comparison](comparison.json) lists
the particle IDs for each assignment. For the next common output at
redshift 39 we fix the paired IDs in advance and report the unpaired
cells separately. Use the same 111 pairs for the primary comparison,
including the interval from redshift 48.982 to 39.

The [independent check](verify.py) verifies membership, uniqueness,
the allowed density differences, and the mass sums in every frame.
The original job manifests refer to the working directory on
Grammar. The following commands check the archive from a checkout
of the repository.

```bash
set -eo pipefail
sha256sum --strict -c bundle.sha256
sha256sum --strict -c artifacts.sha256
python3 -IsB verify.py | cmp - summary.txt
```
