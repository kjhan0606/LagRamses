# How much does the radial gas structure of DDO 154 change the RAR test?

The [twelve-ring comparison](ddo154_acceleration_2026-12-21.md)
measured the difference between two acceleration profiles. A smooth
halo or the large-scale structure of a disc can also contribute to
that difference. Here we change the input gas profile and ask which
part of the predicted difference responds. We chose the smoothing
after studying this galaxy. This is an exploratory test.

## Changing the source

The [calculation](tools/ddo154_gas_structure.py) uses the 26 tabulated
H I surface densities at intervals of 15 arcsec, including the inner
rings. We keep the first and last two densities fixed. On each mesh
we minimize

    sum((s − s0)²) + λ sum((D s)²)

where s0 is the original gas profile and D takes second differences
with coefficients (1, −2, 1). We use λ = 1 and 16 as sensitivity
choices. The fit assigns equal weight to each annulus. The weights
for the two constraints come from depositing each basis profile on
the actual mesh. The total deposited gas mass and its first radial
moment stay fixed. We check positivity, exact recovery at λ = 0 and
preservation of a linear profile. The profile can vary slightly
across meshes because the weights depend on the grid. This is a
controlled redistribution and does not estimate measurement errors
in H I.

The stellar profile, helium factor of 1.33, distance of 4.04 Mpc,
stellar mass-to-light ratio of 0.5 and gas scale heights of 0.20 and
0.65 kpc follow the original calculation. The 64 kpc periodic box
has cell widths of 250, 125 and 62.5 pc. The 128 kpc box uses 125 pc.
Each static calculation solves both three-dimensional Poisson equations.
The effective speed on a ring comes from the median inward radial
acceleration at 64 azimuths. We check the original accelerations
at 125 pc for both heights before changing the mass distribution.

## Comparing the responses

Write B and Q for the Newtonian baryonic and QUMOND accelerations.
In each case Δ denotes original minus smoothed. The change in the
QUMOND minus halo prediction is ΔQ − ΔB. All 18 fixed NFW haloes
cancel in this difference. We check the cancellation numerically for
each choice. A halo that evolves with the disc could respond to the
redistribution.

For the pressure-corrected circular speeds we apply the same
[acceleration contrasts and covariance](ddo154_acceleration_2026-12-21.md)
to each profile. D is the length of the whitened QUMOND minus NFW
prediction. We also compute R, the length of the whitened change
ΔQ − ΔB after the same contrast. R measures the effect of changing
the source on the model comparison. It generally differs from the
change in D because the vectors need not be parallel.

[Grammar 1798244](results/ddo154_gas_structure_1798244/summary.json)
reproduced the earlier summary and solved the new fields. The amount
redistributed is one half the integral of the absolute difference
in surface density, divided by the total gas mass. It ranges from
0.57 to 0.58 per cent at λ = 1 and 2.04 to 2.05 per cent at λ = 16.
The table gives ranges at 62.5 pc across two scale heights, two
velocity covariance choices and all halo assignments. The last column
gives the fractional change in squared separation, 1 − D²(smooth)/D²(original).
A negative value means that smoothing increased the separation.

| Statistic | λ | R | Fractional decrease in D² |
|---|---:|---:|---:|
| Matched pairs | 1 | 0.060–0.125 | 0.290 to 0.393 |
| All three-ring contrasts | 1 | 0.091–0.176 | −0.037 to 0.038 |
| After removing cubic trends | 1 | 0.075–0.163 | 0.058 to 0.204 |
| Matched pairs | 16 | 0.263–0.538 | 0.900 to 0.998 |
| All three-ring contrasts | 16 | 0.411–0.751 | −0.331 to −0.125 |
| After removing cubic trends | 16 | 0.346–0.715 | −0.253 to 0.060 |

For the matched pairs at λ = 16 the whitened change in the response
vector from 125 to 62.5 pc is at most 0.017. Doubling the box at 125 pc
changes the vector by less than 0.001. The response is larger than
these numerical shifts. The mass redistribution affects the two
statistics in opposite ways. A statistic that distinguishes the
profiles over many rings can depend strongly on their overall shape.
The large fractional decrease for the matched pairs starts from a
small separation. It is not a fraction of the observed acceleration.

## Are the original pairs still matched?

[Grammar 1798269](results/ddo154_gas_match_1798269/summary.json)
checked all 1728 predicted distances against direct covariance solves.
The original pair selection required the outer and inner baryonic
accelerations to agree within 0.05 dex. At λ = 1 both pairs passed
on all eight grids and thicknesses. At λ = 16 the difference for
150 and 240 arcsec was −0.042 to −0.040 dex. For 180 and 270 arcsec
it was −0.061 to −0.055 dex. This second pair no longer met the
selection criterion in any configuration. The 90–99.8 per cent
decrease above therefore describes fixed radii with different
baryonic accelerations.

The two observed contrasts are +0.486 ± 2.385 and −0.931 ± 2.211 in
units of 10⁻¹² m s⁻² under independent velocity errors. The associated
rings overlap. We include the covariance of the contrasts when
combining them. For a model with smoothed prediction m we fit a
coefficient c in m + c t, where t is the difference between its
original and smoothed predictions. The two endpoints are 0 and 1.
We do not interpret the interpolated curve as a new solution.
The formal error in c is the reciprocal of the whitened length of t.
With the stronger smoothing at 62.5 pc it ranges from 1.52 to 3.13
for QUMOND and from 8.35 to 17.64 for the halo model. The observations
cannot resolve the two endpoints in either model under these assumptions.
We hold the measured pressure correction and the covariance fixed
throughout. A new gas distribution need not have the same pressure
gradient or measured rotation speed in a live system.

## Holding the four baryonic accelerations fixed

[Grammar 1798284](results/ddo154_gas_fixed_1798284/summary.json)
repeated the λ = 16 experiment with four additional constraints.
At 150, 180, 240 and 270 arcsec each median inward Newtonian
acceleration must equal its value in the original disc. The two
members of each pair still differ from each other by the original
offset. This procedure fixes the radial component at the selected
angles. It leaves the vertical forces and the surrounding rings free.

The [solver](tools/ddo154_gas_fixed.py) projects the vertical part
of the inverse discrete Laplacian onto the first cell above the
midplane. This gives a two-dimensional operator for each exponential
layer. We apply it to each gas annulus and to the stellar disc.
We evaluate all 64 azimuths independently. The two central order
statistics determine the median. We solve the quadratic problem
with those azimuths fixed and check the median again after sorting
the new values. This constructs a feasible profile. We make no claim
of global optimality across all possible changes of azimuth order.

We verified the original and adjusted fields using the full 3D
Poisson solver. The largest fractional change of the four constrained
accelerations was 8.66 × 10⁻¹⁵ over the eight cases. At 62.5 pc the
redistributed fraction is 1.01 per cent for the thinner disc and
0.88 per cent for the thicker one. The norm of the second differences
in surface density fell to 56 and 58 per cent of the original values.
Since the amount of gas moved also changes, comparing with the
earlier λ = 16 result cannot isolate the cost of the four constraints.

For the two paired contrasts at 62.5 pc we obtain D = 0.280–0.689
before smoothing and 0.203–0.517 after smoothing. The decrease
in D² is 36.4–51.9 per cent when evaluated separately for each case.
The length of the response is 0.078–0.176 in the same whitened units.
In QUMOND alone the shift is 0.096–0.218. For Newtonian baryons
plus the fixed halo it is 0.018–0.041. The change in the squared
observational residual has magnitude below 0.44 in every case.
These shifts are too small to identify either gravity law from
the paired measurements.

## Where does the response arise?

[Grammar 1798297](results/ddo154_gas_centres_1798297/summary.json)
separated the signed response of each pair into the value at the
outer centre minus the value at the inner centre and the contribution
from the adjacent rings. Their sum reproduces the original calculation
to an absolute tolerance of 10⁻¹³ in the table units. At all four
centres the QUMOND acceleration changed by less than 0.10 per cent
in every case. Off centre, the two profiles produce larger changes.

![Changes in the DDO 154 gravitational accelerations](results/ddo154_gas_centres_1798297/response.png)

[PDF figure](results/ddo154_gas_centres_1798297/response.pdf).
Shading identifies the four Newtonian constraints. Each point gives
the original minus smoothed acceleration on a 62.5 pc mesh. The halo
cancels from this difference. Each gas thickness has its own adjusted
profile. The lines connect measured radii.

| Height (kpc) | Pair (arcsec) | Centres | Neighbours | Sum |
|---:|---|---:|---:|---:|
| 0.20 | 150, 240 | +0.0142 | +0.1539 | +0.1680 |
| 0.20 | 180, 270 | −0.0046 | +0.0697 | +0.0650 |
| 0.65 | 150, 240 | +0.0108 | +0.0856 | +0.0965 |
| 0.65 | 180, 270 | −0.0044 | +0.0371 | +0.0327 |

All entries refer to ΔQ − ΔB in units of 10⁻¹² m s⁻² before whitening.
The contribution from neighbouring rings dominates both pairs.
For the second pair the centres partially cancel it. The response of
a three-ring statistic therefore cannot by itself establish a large
change in the RAR at fixed baryonic acceleration. The result concerns
one perturbation of a static pilot disc. It does not bound every mass
redistribution or predict the response of a live cosmological halo.
For independent galaxies, report the centre and neighbour terms
separately and check that the selection still holds after each change
of the input mass model.

## Reproducibility

The four linked job directories contain the submitted scripts, source
revisions, input and result hashes and compact outputs. Each script
takes its recorded revision as its sole argument. The two field jobs
requested four CPU cores and 12 GiB each. The two table analyses
requested one core and 1 GiB each. No RAMSES dumps were produced.
