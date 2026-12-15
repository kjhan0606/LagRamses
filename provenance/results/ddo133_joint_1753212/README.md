# DDO 133 joint acceleration bends

Grammar 1753212 completed on grammar007 in 4 s. The calculation
uses [c56cfc0](https://github.com/kjhan0606/LagRamses/tree/c56cfc0c721807bcb3f4df55af8a9ed8902a1e42)
and the [four force tasks](../ddo133_field_1753130/README.md).
The [selection](../ddo133_maps_1753106/README.md) predates the gravity
calculation. The data include 16 QUMOND sources, 144 NFW combinations,
and 144 DC14 combinations per mesh. All DC14 mass ratios passed the
shared domain check. The radial extrapolation and a spherical halo
remain modelling assumptions. No observed velocities enter the fit.

## Joint distances on the 62.5 pc mesh

The statistic is the minimum over pairs of the maximum absolute
difference between signed bends in log10 acceleration, in dex.
A single pair applies at every radius. Each matched comparison
uses 144 pairs. Independent alternatives give 2304 pairs. The
following rows use the azimuthal mean and both centres.

| Set | Halo | Matched | Independent | Independent with published centre fixed |
| --- | --- | --- | --- | --- |
| 20 broad | NFW | 0.009215 | 0.003387 | 0.006975 |
| 20 broad | DC14 | 0.004321 | 0.003193 | 0.003813 |
| 4 outer | NFW | 0.008071 | 0.000891 | 0.005039 |
| 4 outer | DC14 | 0.004095 | 0.000599 | 0.001016 |

For the independent outer minima the maximum change in the signed
difference at the same pair upon refinement is 0.000357 dex for NFW
and 0.000247 dex for DC14. Doubling the box at 125 pc changes the
differences by at most 0.000037 and 0.000038 dex for the same pairs.
The comparisons measure discrete changes and supply no error bound.

## Reference frame and interpretation

The signed ring means are invariant to subtraction of the central
acceleration. The median QUMOND bend changes by up to 0.10870 dex
in the broad set and 0.03581 dex in the outer set. On the fine mesh,
four broad QUMOND cases have one or more nonpositive radial forces
after centre subtraction. The original frame has none over the same
radii. Requiring all rays to point inward in both frames on all
grids raises the matched broad distances to 0.009528 and 0.005637 dex.
The independent broad distances do not change. Every outer case
retains inward forces on all selected rays.

The sign of the paired mean QUMOND excess is positive on all grids
at the 110, 143, and 165 arcsec triplet for both halo families.
The separately varied ranges overlap. A triplet selected after
inspection requires independent validation.

## Products

- [summary.csv](products/summary.csv) contains all distances, limiting
  triplets, selected pairs, and changes at fixed settings. The
  pointwise comparison allows a new pair at each triplet.
- [ranges.csv](products/ranges.csv) contains marginal extrema,
  the extrema of matched differences, and the signed gap between
  independently varied prediction ranges.
- [support.csv](products/support.csv) lists the counts of cases with
  inward forces and the maximum median bend change between frames.
- [models.csv](products/models.csv) indexes the first axis of
  [vectors.npz](products/vectors.npz). The second axis gives the
  azimuthal mean, the original median, and the median after centre
  subtraction. The final axis indexes the corresponding triplet list.
  The indices refer to the 15 rings in order of increasing radius
  starting at zero.
