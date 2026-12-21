# Spatial correspondence of gas peaks at z ≃ 9

The densest regions tend to lie nearer to one another in the two
simulations than in translated catalogues. The comparison does not
identify an individual galaxy in both runs. The parent runs share
primordial phases and differ in their transfer functions, expansion
histories, matter content and gravity. We use this result to select
regions for a zoom. A common large-scale pattern alone cannot isolate
a change in gravity.

## The two parents

The two 256³ calculations reach a = 0.100030916 in the same 100
comoving Mpc/h box. The cell width is 0.390625 comoving Mpc/h, or
57.90 proper kpc at this epoch. The QUMOND parent 1795165 has no CDM
and uses a phenomenological Λ background.

[Grammar 1798809](results/peak_lwide_parent9_1798809/) completed 368 steps
in 3 h 19 min 6 s. It wrote the one scheduled output of 5,508,377,264
bytes and no backup. [The recovery plan](peak_lwide_2026-12-21.md)
specifies the effective inputs and the change to diagnostic precision.
The maximum absolute energy residual in the transport and first kick
was 6.49 × 10⁻²¹ in the ordinary printed inventory and 9.94 × 10⁻²⁷
with wide sums for the same updates. The latter passed the original
limit of 10⁻²¹ at every step. [The checks](results/peak_lwide_parent9_1798809/precision.json)
also passed for mass and all three momentum components. The numerical
state still evolved in binary64.

[Grammar 1798822](results/peak_linear_compare_1798822/modes.csv)
compared each gas field with the linear GR continuation for its own
initial conditions. Over 1 ≤ kL/(2π) < 32 the gas density contrast
has rms 0.3275 in ΛCDM and 0.7827 in QUMOND. The GR references give
0.3191 and 0.00741 respectively. These are finite-volume measurements
of this realization. The gas-only GR reference provides no relativistic
MOND transfer function. [Aperture growth](results/peak_parent_growth_1798821/populations.csv)
and [physical expansion](results/peak_z9_flow_1798831/summary.json)
are separate measurements.

## Peaks and proximity

[Grammar 1798823](results/peak_z9_peaks_1798823/summary.json) selected
maxima of the mean gas density in 33 cells within two grid intervals.
Candidates had to exceed the box mean and be maxima in a periodic
9 × 9 × 9 neighbourhood. We found 56 QUMOND and 7,649 ΛCDM peaks.
Of these, 44 and zero respectively showed contraction in proper
coordinates at both two and four grid intervals. Four QUMOND peaks
also passed the centring and excision tests and had contraction
along all three principal axes at both radii. A gas peak on these
scales cannot establish a bound galaxy or a rotating disc.

At the original four-cell matching radius we found seven
[unique pairs](results/peak_match9_1798834/summary.json). Each
member must be the other's nearest neighbour and neither may have
a second candidate within the radius. The 511 periodic translations
gave a mean of 6.05 and a central 95 per cent range of 2–11. None
of the four selected QUMOND peaks had a unique match.

![Cumulative fractions of QUMOND peaks near a Lambda CDM peak](results/peak_z9_proximity_1800140/separation.png)

[PDF figure](results/peak_z9_proximity_1800140/separation.pdf).
The red curve shows the original positions. The band shows pointwise
percentiles over the first 511 translations. The horizontal scales
differ. The right panel uses the 56 highest ΛCDM peaks.

### Exploratory dependence on peak rank

We extended [the first comparison](results/peak_z9_proximity_1800140/summary.json)
to [4,095 distinct translations](results/peak_z9_rank_1800153/summary.json)
of the entire QUMOND catalogue. Each row gives the median distance
from a QUMOND peak to the nearest ΛCDM peak in cells. A translation
preserves the distribution of distances within each catalogue.
The last column counts translations whose median was at most the
observed median.

| Number of ΛCDM peaks | Observed | Median of translations | Count out of 4,095 |
|---:|---:|---:|---:|
| 28 | 30.44 | 48.50 | 8 |
| 56 | 25.10 | 38.48 | 3 |
| 112 | 21.66 | 30.95 | 7 |
| 224 | 16.32 | 25.50 | 5 |
| 448 | 15.43 | 20.17 | 57 |
| 896 | 11.36 | 16.15 | 12 |
| 1,792 | 10.65 | 12.41 | 325 |
| 3,584 | 9.00 | 9.33 | 1,431 |
| 7,649 | 7.31 | 6.75 | 3,597 |

With 56 peaks in each catalogue, the median separation is 9.80
comoving Mpc/h. The closest pair is still 7.07 cells apart.
Reversing the search gives a median of 34.77 cells against 46.47
in the controls, with five translations as close or closer.
None of 4,095 random subsets of 56 ΛCDM positions from the full
catalogue gave a forward median as small as 25.10.

We also standardized the forward medians at each rank threshold
using all 4,096 placements. We counted the translations whose largest
standardized reduction over all nine thresholds reached the observed
reduction at 56. There were 34. This comparison accounts for the
nine thresholds only. We chose the statistic after examining these
parents. Neither the translations nor the subsets provide independent
cosmological realizations. The next independent test needs new phases
and a fixed selection statistic.

## The second QUMOND peak

At (15, 226, 88) the nearest ΛCDM maximum lies 7.07 cells away.
It ranks 4,725 in that catalogue. For the ΛCDM top 56 the nearest
distance grows to 12.25 cells. At this location the second QUMOND
peak cannot serve as a matched ΛCDM object.

[The gravity calculation](results/peak_z9_gravity_1798833/summary.json)
subtracts bulk acceleration and projects the field onto the inward
displacements weighted by gas mass. At radius two the QUMOND field
gives 5.39 × 10⁻¹¹ m/s² on its own gas distribution. The ΛCDM
field gives 5.83 × 10⁻¹³ m/s² on its own matter distribution.
Evaluating QUMOND on the ΛCDM gas instead gives 1.09 × 10⁻¹² m/s².
This illustrates the importance of the changing source. These
quantities are neither circular accelerations nor galaxy RAR points.
At radius four the projected Newtonian field of the ΛCDM gas points
outwards, precluding a positive acceleration ratio there.
The [source smoothing test](peak_z9_direction_2026-12-21.md)
also limits the interpretation of radial trends.

[The ID analysis](results/peak_idtrace_1799921/summary.json)
followed 16,777,216 equal-mass ΛCDM particles from the lattice to
the final snapshot. [Grammar 1800106](results/peak_tier_origin_1800106/summary.json)
compared the source cells of the arriving particles with the planned
L14 mask at the initial epoch. The last column gives the fraction of
their combined initial volume sampled at L14 before extra buffering.

| Radius at the endpoint | Arrivals | Fully covered | Partly covered | Outside | Volume at L14 |
|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 1 | 1 | 0 | 99.18% |
| 1 | 8 | 2 | 6 | 0 | 90.04% |
| 2 | 41 | 7 | 33 | 1 | 58.05% |
| 4 | 252 | 7 | 74 | 171 | 13.61% |

The two particles in the centre originated in (15, 227, 87) and
(15, 227, 88). All 41 source cells at radius two fit within the
L11 region, but even with the expected ΛCDM buffer only 61.07 per
cent of their volume reaches L14. This is a coverage test on coarse
trajectories. It cannot measure the fraction of low-resolution
particles in a later galaxy.

Keep this site as a test of how the same initial region evolves.
For a galaxy comparison, select the source volume from the measured
CDM and gas histories and check final contamination. Requiring
each halo to centre on this QUMOND maximum would bias the sample.
The [matched input study](peak_tier_control_2026-12-21.md)
addresses a separate question about the effect of resolution.
