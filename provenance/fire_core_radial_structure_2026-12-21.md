# How much of the distinction between the force laws survives in the radial profile?

The [time-dependent reconstruction](fire_core_momentum_2026-12-21.md)
placed the gas closer to the simulated total field in five out of five
galaxies. After removing the overall amplitude, three of the five were
closer to the total field. After also subtracting a linear trend with
radius, only two were closer. In just one of these, m11b, was the
reconstruction error smaller than the separation of the fields.

## What changed in the comparison

This exploratory test follows the comparison in absolute units.
We use the same six overlapping windows at 7.25–9.75 kpc and the same
gas. The pilot m11h appears in the tables on disk but does not enter
the five-galaxy counts. Each profile y contains six signed estimates
in squared speed units. L denotes the Newtonian field of all matter
in the aperture and Q denotes static QUMOND for the same baryons.
E denotes the estimate from the gas.

We applied the following transformations T separately to E, L and Q.

1. Use y directly.
2. Divide y by its own rms over the six windows. This removes
   sensitivity to multiplication by a positive constant and allows
   negative estimates to enter the comparison.
3. From each normalized profile subtract the least-squares fit of a
   constant and a term linear in the window centre R with equal weights.
   This leaves four components in a basis orthogonal to both terms.
   They describe departures from a linear trend in squared speed.
   Smooth curvature also contributes. These components do not identify
   the radii of individual gas rings.

For each transformation we report rms[T(E) − T(L)] / rms[T(Q) − T(L)].
A ratio of one means that the reconstruction error equals the separation
between the two force profiles. The nearer field follows separately
from the distances to both profiles. No covariance estimate or
significance level enters either comparison.

## Three-dimensional results

The [scores](results/rar_fire_radshape_1798182/scores.csv) below use all gas,
the short time interval and the 512³ grid. The last column gives the
rms separation after both transformations in units of the individually
normalized profiles.

| Galaxy | Absolute profile | Normalized | Linear trend removed | Nearer after both | Separation after both |
|---|---:|---:|---:|:---:|---:|
| m11b | 0.031 | 0.044 | 0.046 | L | 0.01128 |
| m11d | 0.113 | 2.445 | 38.532 | L | 0.00096 |
| m11e | 2.421 | 3.488 | 19.815 | Q | 0.00351 |
| m11i | 0.313 | 7.853 | 129.960 | Q | 0.00091 |
| m11q | 0.060 | 0.858 | 7.549 | Q | 0.00321 |

In m11q the reconstruction closely followed the absolute force. Removing
the amplitude and slope reduced the distinction between the two fields
enough to reverse the ranking. In m11d the ranking survived even though
the error exceeded the separation by a factor of 39. In each of the
four galaxies other than m11b the error exceeded the separation after
both transformations for the short, wide and quadratic estimates.
All three choices placed the same two galaxies closer to L.

The same rankings held on the other two grids for the short derivative
after both transformations. We [measured](results/rar_fire_radshape_1798182/grid.csv)
the largest rms change in L, Q or their difference relative to the
512³ separation, after applying the same transformation. With 256³ cells
in 64 kpc the change reached 16.2% in m11d. With 384³ cells in 96 kpc
it reached 34.6% in m11i. The latter comparison also changes the box
size. Both changes were below 4% in m11b. These tests cover the field
calculation for the same particles. They do not test convergence of
the gas dynamics.

## Consequences for observations

In the five galaxies only m11b passed the regularity cuts in the
[projected comparison](results/rar_fire_radshape_1798182/maps.csv).
With a 2 kpc beam and the pressure correction, seven of its eight
directions lay closer to the projected L profile after removing
amplitude and slope. The median ratio was 0.381. With a 1 kpc beam
the count fell to six and the median was 0.394. Rotation alone gave
eight of eight for both beams, with larger median ratios of 0.484
and 0.429. The pressure correction improved the median yet reversed
the ranking for some lines of sight. No direction in the other four
galaxies gave a ratio below one at 2 kpc with the correction.

These projections assume exact geometry and omit instrumental noise.
Multiple directions through m11b probe one galaxy. A useful next
test in matched zooms is to predict changes in the radial profile at
fixed baryonic acceleration and then compare with gas maps under the
same angular resolution and selection. The absolute profile, its
radial trend and departures from that trend should be reported
separately. A small residual in the absolute RAR alone does not
show that the gas traces the smaller radial variations in gravity.

## Reproduction

Grammar [1798182](results/rar_fire_radshape_1798182/job.sbatch) ran
[the analysis](tools/rar_fire_radshape.py) at revision 4391dd64 with
one CPU and 1 GiB. The job checked 14 input tables against their
archived checksums, reproduced the original absolute errors for all
six hosts and checked the projected counts and median ratios. It
tested scale invariance and removal of a known linear trend. It read
no new snapshots or observational data.
