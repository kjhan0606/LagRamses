# Gas morphology at fixed mean baryonic acceleration in DDO 99 and DDO 190

## Which observations enter?

The [DDO 154 test](ddo154_gas_structure_2026-12-21.md) changed the
radial mass profile while constraining the Newtonian acceleration at
four specific radii. Most of the change in the paired statistic came
from neighbouring rings. Here we ask a different question. How much
does the QUMOND prediction change when *every* ring keeps its mean
Newtonian radial acceleration but the gas has a different distribution
in azimuth?

These two galaxies have [S4G imaging](results/angst_star_1763973/README.md)
and [VLA-ANGST integrated H I maps](results/angst_hi0_1763900/README.md)
from [Ott et al.](https://doi.org/10.1088/0004-6256/144/4/123).
We used no measured rotation speeds, velocity fields or channel
cubes. Both galaxies had already entered the [opposing-sector
analysis](results/angst_match_1764102/README.md). Neither qualified
as a match on every ray in both reference frames. We keep that result.
The new test does not impose equality along opposing rays or between
different radii. It compares models of the same image before and after
a controlled transformation. Both objects remain exploratory.

## What is held fixed?

For a deprojected gas layer G, let T rotate all its pixels about the
photometric centre by 90 degrees. Let S denote the stellar layer.
Each of G, TG, T²G and T³G has the same mass at every radius. Their
mean P G has fourfold symmetry. It still contains structure at angular
harmonics divisible by four. The stellar mass and the dark halo are
fixed when changing G. We rotate the gas in the disc plane after
deprojection and before deposition. The transformed images need not
describe equilibrium discs. No estimate of an intrinsic light or gas
profile below the beam scale enters the calculation.

Let B(S,G) and Q(S,G) denote the azimuthal means of the inward radial
accelerations of the Newtonian baryons and of the full QUMOND solution.
The square horizontal grid, cloud-in-cell deposition, discrete Poisson
operator, gradient stencil and 360 evenly spaced angles all respect
quarter turns. Linearity then gives

    B(S,G) = B(S,TG) = B(S,T²G) = B(S,T³G) = B(S,P G).

This symmetry applies to all rings inside the box. We verify the
identity numerically at 40, 72 and 104 arcsec. A fixed halo added
linearly preserves this equality. A scalar RAR applied to B also
gives the same prediction in each case. A local relation applied
separately to rays before averaging need not do so.

Define Qmean as the mean of the four separate Q solutions for
the four gas orientations at fixed S. Then

    Q(S,G) − Q(S,P G) = [Q(S,G) − Qmean] + [Qmean − Q(S,P G)].

The first term compares the observed alignment of the two maps with
the four orientations. The second measures how averaging the source
before solving changes the mean prediction. These signed terms can
cancel. No arbitrary partition of the power is required. All the
quantities refer to physical radial force. The reported speed
equivalent uses the square root of radius times mean force. The
experiments do not solve for the streaming speed of the gas.

## Verification and scale of the effect

[Grammar 1798344](results/angst_phase_1798344/summary.json) reproduced
the [original ray values](results/angst_field_1763985/README.md)
for two galaxies, two mass-to-light ratios and three periodic meshes.
The code uses the same exponential layers, 100 pc for the gas and
200 pc for the stars. It keeps the outer gas, truncates starlight at
136 arcsec and uses the natural-weighted H I image in the reference
geometry. No external field was imposed. The additional cases include
a common rotation of both layers, averaging only the stars and
averaging both sources. A common rotation must shift the angular
samples by 90 places. We check that property for both fields. The
Newtonian test also verifies linearity on individual rays before
averaging. The largest change in mean baryonic acceleration across
all operations was 1.12 × 10⁻²⁶ m s⁻² or less.

[Grammar 1798365](results/angst_phase_geometry_1798365/summary.json)
varied the isophote used for the geometry, intrinsic flattening,
stellar mass-to-light ratio (0.5 or 0.7) and imaging weights. Each
of the [eight disc geometries](results/angst_plane_1764067/README.md)
uses its own deprojection. The natural and robust reductions come
from the same observations. The robust DDO 190 map contains negative
flux. We set the negative masses to zero and rescaled the positive
masses to the signed total. Both totals were checked against the
[flux measurements](results/angst_mass_1763960/README.md). The two
images also differ in resolution and mask. Neither comparison alone
isolates the contribution from negative flux. Astropy applied the
SIP distortion terms as in the earlier image reduction despite the
missing SIP suffix in the image header.

The table uses the original minus the fourfold-averaged gas prediction
divided by the original QUMOND acceleration. A negative value means
that averaging the gas increased the acceleration. The span measures
the maximum minus minimum over four separate rotations, divided by
the same original force. Values cover 32 settings on a 192³ mesh with
8 arcsec cells. The ranges are sensitivities to choices in the analysis.

| Galaxy | Radius (arcsec) | Change (%) | Span (%) | Equivalent speed change (km/s) |
|---|---:|---:|---:|---:|
| DDO 99 | 40 | −0.933 to −0.376 | 0.786–1.007 | −0.072 to −0.036 |
| DDO 99 | 72 | −0.469 to −0.090 | 0.337–0.851 | −0.052 to −0.012 |
| DDO 99 | 104 | −0.373 to +0.032 | 0.194–0.349 | −0.053 to +0.004 |
| DDO 190 | 40 | −0.193 to −0.101 | 0.028–0.083 | −0.027 to −0.015 |
| DDO 190 | 72 | −0.164 to −0.083 | 0.036–0.072 | −0.029 to −0.016 |
| DDO 190 | 104 | −0.148 to −0.069 | 0.014–0.034 | −0.028 to −0.013 |

![Changes at fixed mean baryonic acceleration](results/angst_phase_report_1798379/phase.png)

[PDF figure](results/angst_phase_report_1798379/phase.pdf).
Dots and bars show the median and full range for each imaging choice.
Crosses show both stellar masses at 4 arcsec in the nominal geometry.
[Grammar 1798379](results/angst_phase_report_1798379/summary.json)
recomputed the response and its nonlinear term from the individual solves
and matched the reference cases in the two calculations.

At 40 arcsec in DDO 99, the fractional response on the 384³ mesh
was −0.722 and −0.445 per cent for the two stellar normalizations.
Compared with 8 arcsec sampling the shifts are 0.019 and 0.032
percentage points. At 72 arcsec the corresponding shifts reach 0.107
and 0.080 points. In the latter case this exceeds the size of the
fine-grid response. Changing the box from 1536 to 2304 arcsec at
8 arcsec sampling changed the fractional response by less than
0.0022 percentage points in both galaxies at all three radii.
A larger box alone cannot establish spatial convergence.

## Could averaging a nonlinear local relation give a similar effect?

[Grammar 1798393](results/angst_phase_local_1798393/summary.json)
uses only the natural-weighted maps. We reconstructed the Newtonian
gas and stellar vectors separately by linear interpolation and
extrapolation in stellar mass-to-light ratio using the saved midplane
fields. In polar components a quarter turn shifts the samples by
90 positions. This gives the Newtonian field of the averaged gas
without repeating the 3D calculation. We verified the original
angular samples and both mean accelerations against the corresponding
full solves.

We used the same simple ν with a₀ = 1.2 × 10⁻¹⁰ m s⁻². The radial
prescription multiplies the inward radial acceleration at each
angle by ν evaluated on that component. The vector prescription
uses the magnitude of the in-plane Newtonian field in ν before
multiplying the radial component. The discrete midplane average
cancels the vertical component by reflection symmetry. The circular
average comes last in both cases. Neither prescription solves the
second Poisson equation.

For DDO 99 at 40 arcsec, M/L = 0.5 and 4 arcsec sampling, the
changes as percentages of the original QUMOND acceleration are

| Method | Original minus averaged gas (%) |
|---|---:|
| Apply ν to the ring mean | 0.000 |
| Apply ν to the local inward component | −0.482 |
| Apply ν using the local vector magnitude | −2.782 |
| Solve the 3D QUMOND equations | −0.722 |

A nonzero response at fixed mean baryonic acceleration can therefore
arise in a local calculation. The size depends on how the force
enters the nonlinear relation. In the 16 natural-weighted settings at
8 arcsec the vector prescription gives a more negative response than
QUMOND in every ring. At 40 arcsec in DDO 99 the difference ranges
from 1.01 to 2.81 percentage points. The radial prescription differs
from QUMOND in either direction there. These diagnostics do not
separate a continuum curl contribution from discretization effects.

The predicted velocity shifts for the gas averaging experiment are
small. Neither the sign nor the magnitude supports a claim that
observations distinguish QUMOND from a live ΛCDM halo. Such a halo
may respond to changes in the disc. The comparison also omits pressure
gradients, kinematic projection, beam convolution of line profiles
and changes of the dynamical centre. An observational sample would
need independently established sensitivity to the predicted shifts.

## Reproduction

Each linked result directory provides its script and revision. Pass
the recorded revision as the only argument to the corresponding
batch script. Verify the archived 1798344 progress log after
decompressing progress.txt.gz as in the report script. The two
field jobs requested four CPUs with 56 GiB total and eight CPUs
with 6 GiB each respectively. The two table jobs requested one CPU
and 2 GiB each. No snapshots or backups were produced.
