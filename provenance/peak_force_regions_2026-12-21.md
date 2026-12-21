# What does matching the inward baryonic acceleration select near z = 9?

The [two parent runs](peak_z9_parent_pair_2026-12-21.md) share
primordial noise in one 100 comoving Mpc/h box. They differ in
the transfer functions, background expansion, dark matter content
and gravity. Each 256³ cell spans 57.90 proper kpc at a = 0.100031.
Our radii of 2 and 4 cells enclose 33 and 257 cells, respectively.
These are measurements of relative peculiar acceleration at
roughly 116 and 232 proper kpc. We do not infer circular speeds,
galaxy counts or an observed radial acceleration relation.

## Acceleration and sample selection

[Grammar 1799366](results/peak_force_terms_1799366/summary.json)
evaluated the [same 21,918 positions](peak_force_terms_2026-12-21.md)
as the early calculation. All 620 direct comparisons with the previous
apertures agreed to within 6.1 × 10⁻²⁶ m s⁻². The QUMOND field
agreed with the native vector field to relative L2 error 1.31 × 10⁻¹⁴.
We checked the ΛCDM potential against the logged energy. The analysis
uses the same centred force stencil on both models.

With the gas field fixed, compare QUMOND with Newtonian gravity
from that gas plus the actual ΛCDM dark field. Repeat on the other
gas field, keeping the dark field fixed. The table counts locations
where this choice of gas changes the sign of the difference.
Use the [8,192 random positions](results/peak_force_regions_1800730/random.csv)
and uniform weights. The last column requires that both Newtonian
gas projections and all four total projections point inward at the
radius in question.

| Epoch | Radius in cells | All positions | All projections inward |
|---|---:|---:|---:|
| z ≃ 49 | 2 | 946 / 8,192 | 144 / 1,991 |
| z ≃ 49 | 4 | 867 / 8,192 | 149 / 2,036 |
| z ≃ 9 | 2 | 5,334 / 8,192 | 776 / 1,367 |
| z ≃ 9 | 4 | 5,416 / 8,192 | 867 / 1,519 |

The comoving radii are fixed. The proper radii and the sites
passing the inward cut change with time. The calculation exchanges
evolved sources instantaneously. The sign changes cannot identify
the separate roles of the initial conditions and later growth.

[Job 1799446](results/peak_force_grid_1799446/summary.json)
checked all 16,777,216 positions and reproduced 263,016 direct
aperture sums to within 1.43 × 10⁻²⁵ m s⁻². Both Newtonian gas
accelerations must point inward and agree within 0.03 dex at both
radii. The [early sample](peak_force_grid_2026-12-21.md) contained
767 sites. At the later epoch we find 11,137. None of the
[127 translations](results/peak_force_grid_1799446/shifts.csv)
reaches that count. Their median is 8,432. All translations use
the same realization. No site passes the acceleration cut at all
six adjacent axial positions as well.

## Spatial overlap

[Job 1800730](results/peak_force_regions_1800730/summary.json)
used the [analysis plan](peak_force_regions_plan_2026-12-21.md)
at 23bedce8. Links up to eight cells long connect 8,783 of the
11,137 matched positions into one component. There are 495
components in total. A chain can link distant sites. The size of
the largest component does not measure the size of an object.

Both total fields point inward at both radii at 11,126 sites.
Of these, ΛCDM has the larger projection at both radii at 10,471
sites (94.1%). The fraction falls to 73.7% with equal weights for
the 490 components with usable sites. It is 178/273 (65.2%)
among sites with no other match within eight cells. At 0.01 dex
the selection changes to 1,248 positions, the largest component
contains 31, and the isolated fraction is 425/471 (90.2%).
Isolation depends on the matching tolerance. The isolated samples
are not nested. The [weights](results/peak_force_regions_1800730/ordering.csv)
test sensitivity to selection and do not provide sampling errors.

Equal weights for occupied cubes of side 8 or 16 grid intervals
give median fractions of 90.1% and 86.1% across eight choices
of the origin. The ranges are 90.0–90.3% and 85.8–86.5%.
The component weights can differ substantially from these
fixed-volume weights because long chains connect distant sites.

## Exchanging the gas field

[Job 1800731](results/peak_force_choice_1800731/summary.json)
at c5c1a674 compares an identical set of 11,064 locations. All
six projections at both radii point inward, including the two
mixed calculations. There are 260 isolated sites in this set.
At each fixed gas distribution we compare its Newtonian
field plus the actual ΛCDM dark field with QUMOND evaluated on
that gas alone. The ΛCDM particles remain fixed in space. The two
evolved gas distributions are the only inputs exchanged in
going from the second line to the third.

| Gas in the comparison | ΛCDM larger at both radii | QUMOND larger at both radii | Other |
|---|---:|---:|---:|
| Each model's own gas | 10,433 | 227 | 404 |
| ΛCDM gas for both | 1,777 | 7,976 | 1,311 |
| QUMOND gas for both | 10,442 | 229 | 393 |

Of these sites, 7,494 switch from larger QUMOND projections to
larger Newtonian projections including dark matter when the gas
is changed from the ΛCDM distribution to the QUMOND distribution.
Only 27 switch the other way. These counts require a reversal
at both radii at the same site. Among the isolated sites the
corresponding counts are 117 and 4. Requiring every comparison
to exceed 0.10 dex in absolute log ratio leaves 3,002 and 3
sites, respectively. Tightening the tolerance on the two gas
accelerations to 0.01 dex instead gives 828 and 0 among 1,241
sites without a minimum difference in total acceleration.

![Force ordering and convergence thresholds](results/peak_force_choice_1800743/regions.png)

[Download the figure](results/peak_force_choice_1800743/regions.pdf).
Job 1800743 reproduced the numerical output of 1800731 byte for byte
when updating the figure layout. The bars use the common positive sample above. Grey indicates
that neither model has a larger inward projection at both radii.
The curves use all 11,137 locations selected on Newtonian gas
gravity. Dashed lines show the two native Hubble rates.

## Physical contraction and expansion history

[Job 1799455](results/peak_force_flow_1799455/summary.json)
measured the gas velocity tensor and mass-weighted convergence
K = −⟨r · u⟩ / ⟨r²⟩ in each aperture. Here r is the proper
displacement from the gas centre of mass and u is the relative
peculiar velocity. The fractional growth rate of the rms radius
of these gas elements is H − K. For each site compare the smaller
of the two K values with the expansion rate H. Require K > H at
both radii. The following [threshold test](results/peak_force_regions_1800730/rates.csv)
holds positions and velocities fixed. Rows give the evolved gas
and columns give the threshold in km s⁻¹ Mpc⁻¹.

| Evolved gas | H = 478.17 (QUMOND background) | H = 1,198.47 (ΛCDM background) |
|---|---:|---:|
| ΛCDM | 25 | 0 |
| QUMOND | 37 | 0 |

The maximum of the smaller convergence rate is 612.49 for ΛCDM
and 718.45 for QUMOND in the same units. Both fall below the
ΛCDM threshold. At the lower threshold, changing the velocity
and density fields still matters. Imposing central overdensity
and robustness to removal of the densest cell and all six centre
shifts leaves one ΛCDM site and nine QUMOND sites. At 0.01 dex
only two sites per model exceed the lower threshold and none
passes those robustness checks. No site has contraction along all
three fitted axes at both radii under either threshold.

A threshold change cannot predict how a different expansion history
would have changed the velocity field. The native counts of 37 and
zero alone cannot establish a gravity effect or select a matched
pair of collapsing galaxies.

All 37 QUMOND sites belong to the largest component of the
original match catalogue. Linking only contracting sites within
eight cells gives ten groups of sizes 8, 8, 5, 4, 4, 3, 2, 1, 1
and 1. At the same lower threshold the 25 ΛCDM sites also form
ten groups. Neither count measures the number of bound objects.

## Directional information absent from the radial projection

[Job 1800742](results/peak_force_vectors_1800742/summary.json)
at 7902bc6d solved both equations on the parent grids again. The
[vector calculation](tools/peak_force_vectors.py) reproduced the
Newtonian and QUMOND aperture projections at all 11,137 sites.
A spatially constant acceleration cancels from the inward
projection. In contrast, the nonlinear QUMOND flux depends on
the magnitude of the full Newtonian field at each face.

At all 11,064 sites with positive projections, the magnitude of
the aperture mean of the Newtonian gas field is larger on the
QUMOND gas at both radii. The median ratios are 5.70 and 5.87.
The corresponding median ratios of internal rms after removing
that vector are 1.04 and 1.15. Requiring both internal rms values
to agree within 0.03 dex leaves 531 locations, with 341 reversals.
Requiring the mean field magnitudes to agree even within 0.10 dex
leaves none in this sample.

We tested the [local estimates](peak_force_vectors_plan_2026-12-21.md)
as diagnostics against the actual field solution. Applying the
interpolation to the full cell vectors recovers 7,388 of the
7,494 reversals in the more common direction. It predicts 7,417
in total in that direction. Subtracting the aperture mean before
applying the interpolation recovers 38 of 7,494 and predicts 128.
These algebraic estimates omit the second Poisson solve. The
relative rms error of the first estimate against the full solution
is 0.99% on the ΛCDM gas and 0.19% on the QUMOND gas in these
specific projections. Subtracting the mean first raises these
errors to 87% and 194%. Agreement in this scalar projection
cannot establish accuracy of a three-dimensional vector field.
The mean includes contributions from the gas within the aperture.
This experiment cannot identify an external field in isolation.

## Is the mean field contrast specific to the selected sites?

[Job 1800755](results/peak_force_bulk_1800755/summary.json)
and [job 1800756](results/peak_force_bulk_1800756/summary.json)
at f6c9a60e used an [independent Fourier reconstruction](tools/peak_force_bulk.py)
of the same discrete Newtonian gas field. We compared both the
inward projections and the norms of the vector means. The grid
calculation reproduced both sets of original match coordinates
exactly. At the late epoch we also checked the mean field norms
against direct sums at all matched positions.

Write R for the ratio of the norm of the Newtonian vector mean
from the QUMOND gas to that from the ΛCDM gas. Both fields use
Newtonian gravity here, excluding CDM. The first two numeric
columns give the medians at the two comoving radii. The third
counts the locations with R > 1 at both radii. The last counts
the locations with |log₁₀ R| ≤ 0.10 at both radii.

| Epoch and selection | R at 2 cells | R at 4 cells | Q gas larger / sites | Similar norms |
|---|---:|---:|---:|---:|
| z ≃ 49, all | 0.421 | 0.428 | 1,092,643 / 16,777,216 | 1,295,661 |
| z ≃ 49, radial matches | 0.322 | 0.322 | 14 / 767 | 26 |
| z ≃ 9, all | 5.753 | 5.844 | 16,766,382 / 16,777,216 | 17,807 |
| z ≃ 9, radial matches | 5.710 | 5.874 | 11,137 / 11,137 | 0 |

The large change extends across the box. Even before the final
inward cuts, the smallest R among the 11,137 late matches exceeds
2.08 at each radius. The sample therefore has no overlap near
equal mean field strength. The largest discrepancy in the
independent inward projections was below 7.7 × 10⁻²⁶ m s⁻².

## Consequences for the zoom comparison

For this realization we cannot control the gravitational environment
by matching two radial baryonic accelerations. In the zooms, report
the vector mean and the internal acceleration separately. Test the
two gravity prescriptions on an identical gas field and report the
evolved comparisons separately. Check the contribution from modes
comparable to the box size and repeat with independent phases before
interpreting the change with epoch. The baryon-only transfer based on
GR and the adopted Λ background remain assumptions. The result
does not determine a relativistic MOND transfer or predict the RAR
of present-day galaxies.
