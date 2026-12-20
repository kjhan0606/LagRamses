# Can the sign of the acceleration gradient distinguish gravity in DDO 47 and DDO 133?

In both dwarfs QUMOND predicts a rise in radial acceleration between
the [two selected groups of rings](dwarf_radial_plan_2026-12-21.md).
Transferring the dark matter directly from the selected FIRE-2 zooms
gives a decline. Redistributing that same dark mass into a core can
restore a rise. The sign tests the radial distribution of dark matter
as well as the force law. We have not opened either resolved velocity
profile for this analysis.

![Predicted change of log acceleration](results/dwarf_mass_shape_1799091/shape.png)

[PDF](results/dwarf_mass_shape_1799091/shape.pdf) · [Predicted speeds](results/dwarf_mass_shape_1799091/predictions.csv)
· [Mass constraints](results/dwarf_mass_shape_1799091/checks.csv)

The upper row shows QUMOND for the baryons alone. The middle row
adds the measured FIRE-2 dark force to the Newtonian disc. The bottom
row replaces that dark matter by a spherical Burkert profile of the
same mass within the host aperture. Thin bars cover the eligible disc
variants for the reference force estimator. Thick bars cover the
reference discs. Symbols mark the median of those reference values.
Only the two halo rows distinguish the hosts. The ranges describe
assumptions about the same galaxy and have no probability weights.

## Predictions before velocity measurement

For both groups we average log₁₀(V²/R) over the radii. S is the outer
mean minus the inner mean. Here V²/R is the azimuthally averaged
inward acceleration in the disc plane. Using a common speed multiplier
leaves S unchanged. We selected 120 and 135″ versus 195 and 210″
in DDO 47 and 66, 77 and 88″ versus 143, 154 and 165″ in DDO 133.
The [earlier three-ring test](results/little_geometry_1756881/README.md)
remains subject to its original spacing rule. The group statistic
uses a wider gap and does not measure the same local change in slope.

[Grammar 1799070](results/dwarf_forces_1799070/summary.json) used
1,526,278 and 6,871,398 high-resolution dark particles inside 20 kpc
for m11b and m11q, respectively. We integrated the ring forces
using the orientation of each host's neutral gas angular momentum
within 10 kpc. The [DDO 154 calculation](ddo154_fire_2026-12-21.md)
agreed to relative tolerance 10⁻⁹ for all twelve radii and all five
estimators checked. For the reference we used a 104 pc Plummer length.
We also tested 52 and 208 pc, spherical enclosed mass and a 114 kpc
aperture for m11b at 104 pc. No particles were rescaled.

[Grammar 1799076](results/dwarf_radial_1799076/summary.json) combined
these accelerations with the existing three-dimensional solutions
for the [DDO 47](results/ddo47_outer_1756508/README.md) and
[DDO 133](results/ddo133_mass_1753409/README.md) maps. Each row below
shows the range of S in dex. The last column gives the smallest QUMOND
value minus the largest transferred value, allowing different baryonic
assumptions. For DDO 47 we included both donors. For DDO 133 we used
only m11b. The [individual trials](results/dwarf_radial_1799076/trials.csv)
give the differences between the stellar masses of each model and donor.

| Galaxy and sensitivity set | QUMOND | Disc plus FIRE halo | Separation |
|---|---:|---:|---:|
| DDO 47 reference | +0.072 to +0.077 | −0.070 to −0.016 | 0.088 |
| DDO 47 eligible | +0.023 to +0.114 | −0.099 to −0.009 | 0.032 |
| DDO 133 reference | +0.060 to +0.114 | −0.038 to −0.027 | 0.087 |
| DDO 133 eligible | +0.036 to +0.149 | −0.066 to −0.011 | 0.047 |

The reference uses the fine mesh, nominal inclination and M/L of
1 in V for DDO 47 or 0.5 at 3.6 μm for DDO 133. Both use the two
H I weightings. DDO 133 also varies the centre, position angle and
light profile. The eligible set includes the available grids,
light and gas models, mass normalizations and dark force estimates.
The DDO 47 fine grid covers M/L = 1 only. The gap has to span two
deprojected beam widths. This excludes the 55° DDO 47 test. Even
including it the two ranges differ by 0.016 dex. The DDO 133 test
uses a conservative width of 24.62″ at the adopted inclination.
This screening does not model the velocity measurement.

## A bound for declining halo acceleration

At a fixed disc, write B for its Newtonian acceleration and H for
a positive dark contribution. To maximize S over all β ≥ 0 in B + βH,
write x = β/(1+β). The factor 1−x cancels, leaving a ratio of products
of linear functions of x for the two groups. We evaluated both endpoints
and all real stationary points on the unit interval, checking the range
against 1001 evenly spaced values. The limit at infinite β is included.

If H is nonincreasing, a constant between the largest outer value and
smallest inner value increases or preserves every outer acceleration
and decreases or preserves every inner one. The maximum over constant
H therefore bounds this entire class. For each eligible baryonic map,
QUMOND exceeds its own bound by at least 0.023 dex for DDO 47 and
0.036 dex for DDO 133. This statement requires the same disc in both
calculations. A different map can have a different bound. A decreasing
density can give a rising acceleration, as the following test shows.

## What can a core reproduce?

[Grammar 1799084](results/dwarf_core_shape_1799084/summary.json)
matched the two mean log accelerations of QUMOND with the Newtonian
disc and a spherical dark component. For a power law ρ ∝ r⁻ᵞ,
the required γ ranges from 0.40 to 0.80 in DDO 47 and from 0.48 to
0.82 in DDO 133. The Burkert alternative uses
ρ = ρ₀/[(1+r/c)(1+(r/c)²)]. Its core radius c ranges from 5.30 to
9.89 kpc and 2.37 to 3.90 kpc, respectively. On the reference discs
the largest discrepancy in the unused middle rings is 0.22 km/s in
DDO 47 and 1.55 km/s in DDO 133. These are fits to theoretical fields.

[Grammar 1799091](results/dwarf_mass_shape_1799091/summary.json)
then fixed the dark mass inside 114 kpc at 4.454 × 10¹⁰ solar masses
for [m11b](results/rar_fire_profile_1795258/host.json) or inside
174 kpc at 1.565 × 10¹¹ solar masses for
[m11q](results/rar_fire_qmass_1795685/host.json). We used one
Burkert profile throughout the aperture. Matching the inner group
alone now fixes the core radius. At the last ring the signed errors
relative to QUMOND on the reference discs are as follows.

| Galaxy | Mass from | Core radius (kpc) | Last speed difference (km/s) |
|---|---|---:|---:|
| DDO 47 | m11b | 4.40–4.48 | −4.64 to −4.15 |
| DDO 47 | m11q | 7.52–7.65 | +0.41 to +0.77 |
| DDO 133 | m11b | 3.44–3.66 | +1.25 to +3.25 |

The extrapolation beyond the measured disc matters. For every
eligible two-parameter fit, the mean density needed between the last
ring and the host aperture is positive and less than the density at
the last ring. Appending a constant shell at that mean density gives
a nonincreasing density and exactly the chosen aperture mass, with no
change to the interior forces. This mathematical construction allows
a discontinuity. It establishes neither equilibrium nor the abundance
of such haloes in ΛCDM. The aperture mass alone cannot break the
degeneracy.

The two FIRE-2 haloes formed with other baryons, and we have not
modelled the response to replacing them. Published global kinematic
information has been seen. The signs concern force-equivalent circular
speeds. Before scoring a velocity field, test how pressure support,
noncircular motions, a warp and beam convolution change S. The
paired cosmological zooms must establish which core sizes and
gradients actually occur with comparable baryon distributions.
