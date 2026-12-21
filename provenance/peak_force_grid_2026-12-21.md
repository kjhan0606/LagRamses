# Two-scale acceleration matches in the full volume

The [earlier search](peak_force_terms_2026-12-21.md) found no joint
match among 8,192 random positions near z = 49. The full search
finds 767 of 16,777,216 grid centres. At this abundance a sample
of 8,192 uniformly drawn positions would contain 0.375 matches on
average. The results are consistent.

## A common coordinate rarely gives a common acceleration

[Grammar 1799427](results/peak_force_grid_1799427/summary.json)
followed [this plan](peak_force_grid_plan_2026-12-21.md) at
0772ffe1. We evaluated the inward component A of the relative
peculiar acceleration in spheres of 2 and 4 grid spacings.
For uniform weights and offsets d from the centre the projection
is −⟨d · g⟩ / √⟨d²⟩. The offsets sum to zero, so the bulk
acceleration cancels. The periodic [convolution](tools/peak_force_grid.py)
reproduced 263,016 direct sums for the six force fields across
the two radii to within 1.18 × 10⁻²⁵ m s⁻². The calculation uses
the same baryon-only GR initial transfer and Λ background for
QUMOND as in the earlier analysis.

Select on the positive Newtonian gas projections alone.

| Tolerance (dex) | 2 cells | 4 cells | Both | No other match within 8 cells |
|---|---:|---:|---:|---:|
| 0.01 | 11,163 | 14,057 | 88 | 83 |
| 0.03 | 33,575 | 42,263 | 767 | 425 |
| 0.10 | 112,485 | 142,704 | 8,290 | 626 |

None of the 767 primary matches survives even one of the six
axial displacements of a cell. The [127 periodic translations](results/peak_force_grid_1799427/shifts.csv)
give a mean of 720.9 and a 10th to 90th percentile interval of
673.6 to 770.0. Fifteen reach or exceed 767. The unshifted count
alone provides little evidence for a preferred alignment. These
translations use one realization and neighbouring apertures
can share cells.

## The force ordering depends on the gas distribution

Among the 767 matches, 692 have positive total inward projections
in each evolved field at both radii. The QUMOND projection exceeds
the ΛCDM projection at both radii in 239 cases. The opposite holds
in 276. To check the dependence on the source, we also evaluate
each force prescription on each gas distribution. The Newtonian
comparison always includes the same actual ΛCDM dark field.

Define B = A(total) / A(Newtonian gas) and take the difference
between models, QUMOND minus ΛCDM, in log₁₀[B(4)/B(2)].
All six projections at both radii are positive at 582 centres.
Using the evolved gas of each simulation gives a median difference
of +0.016 dex, with 10th and 90th percentiles of −0.337 and +0.211.
Switching from common ΛCDM gas to common QUMOND gas reverses the
sign in 119 of 582 cases, including 59 of 285 isolated matches.
Two scalar constraints leave considerable freedom in the source.

The [data](results/peak_force_grid_1799427/matches.npz) store zero-based
coordinates, the count of matching axial neighbours, the periodic
distance to the nearest other match in grid spacings, and values
in units of 10⁻¹² m s⁻². The last two axes of values are radius
(2, 4) and field (NL, NQ, LL, QL, LQ, QQ). NL and NQ are the
Newtonian gas projections. For the last four columns, the first
letter selects the gas and the second the force prescription.

## Physical expansion

[Grammar 1799437](results/peak_force_flow_1799437/summary.json)
used the [original velocity criteria](tools/peak_z9_peaks.py)
at be079632. These radii cover about 23 and 46 proper kpc.
The [calculation](tools/peak_force_flow.py) centres velocities
and positions on the gas with mass weights. The peculiar infall
coefficient C = −⟨r · u⟩ / (H⟨r²⟩) uses the appropriate Hubble
rate in each model. The proper fractional expansion rate of
the selected material's rms radius is H(1 − C).

![Translated counts and the smaller infall coefficient across both radii](results/peak_force_sites_1799454/sites.png)

[Figure PDF](results/peak_force_sites_1799454/sites.pdf) ·
[Measurements](results/peak_force_sites_1799454/summary.json)

Of the 767 sites, 280 have an overdense inner aperture with higher
mean density than the outer aperture in both models. At 752 sites
C is positive at both radii in both models. C never exceeds 0.018
in ΛCDM or 0.069 in QUMOND, even considering each radius separately.
Every matched aperture therefore expands in proper coordinates.
The association between the two infall coefficients in the figure
is conditional on selecting similar gas accelerations.

These matches alone supply no evidence of a shared collapsing
object. They cannot establish identities for a zoom comparison
or measure the RAR of rotating galaxies. Keep the independently
selected overdensities and tagged gas in the zoom programme.
For the [later epoch near z = 9](peak_force_regions_2026-12-21.md),
Grammar 1799446 repeated the match with 0772ffe1 and 1799455
measured gas contraction with be079632. The two epochs differ
both in physical scale and in the locations that pass the cut.
