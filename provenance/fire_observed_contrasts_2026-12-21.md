# Can an observer recover the outer acceleration differences in FIRE-2 m11b?

We test the [three outer pairs](fire_matched_acceleration_2026-12-21.md)
identified in a single simulated ΛCDM galaxy. Their inner and outer radii
are (7.75, 9.75), (7.75, 10.25) and (8.25, 10.25) kpc. These four rings
supply three correlated comparisons. We knew the noiseless signs before
this exercise. The experiment measures sensitivity in this galaxy.
It cannot supply independent detection significance.

## What information does the fit have?

[Grammar 1797123](results/rar_p2_firephoto_1797123/summary.csv) projects the
neutral gas mass proxy at eight azimuths and inclination 60°. A Gaussian
beam of 1 or 2 kpc FWHM acts on the surface brightness and its product
with line-of-sight velocity. We assume the centre, distance, systemic
velocity and receding side are known. We hold the two circular speed
curves fixed at the values calculated from the original simulation.
Geometry errors affect deprojection, ring coverage and the projected
velocity fields. We have not inferred the mass itself from noisy maps.

We estimate inclination and position angle solely from the brightness
map. We subtract the beam variance from both diagonal entries of the
matrix of second moments about the known centre. For a thin axisymmetric
disc the square root of the smaller to larger eigenvalue ratio estimates
cos(i). Beam subtraction assumes no truncation and finite apertures can
bias it. The code checks the angles on three projected Gaussian discs.
For m11b the 2 kpc beam gives median inclinations of 53.46°, 59.55° and
59.69° for apertures of 10 kpc, 15 kpc and the full image. The 15 kpc
aperture gives 56.87° to 62.12° across the eight directions.

The thin disc model assigns velocities using the deprojected sky radii.
We interpolate each [force profile](results/rar_fire_extended_1797098/extended.csv)
in speed at 125 pc spacing to 20 kpc and hold the last speed beyond that
radius. We separately convolve the model brightness and its product
with velocity, and fit the coefficient of sin(i) cos(θ) in each ellipse.
The mask uses the measured brightness on both sides of the minor axis
and the [force checks](results/rar_fire_compare_1797080/force_checks.csv).
We use the same rings to compare both models. The RMS error weights
each supported ring equally.

With no added noise the total Newtonian prediction wins all eight
directions for both beams when we infer the angles within 15 kpc.
This holds for the actual brightness, the blurred brightness used as
a proxy for the source and five or twenty Richardson–Lucy iterations.
Forcing the inclination to 65° at the original position angle and using
twenty iterations instead yields two reversals at 1 kpc and one at
2 kpc. Both 50 and 100 pc pixels give the same ordering in the two
sensitive directions at 45° and 225°. At 1 kpc the fixed sky comparison
of velocity centroids gives only one reversal. The mask and the estimator
matter. We use 100 pc pixels and a 15 kpc aperture below.

## Correlated errors and synthetic controls

[Grammar 1797138](results/rar_p2_fireobs_1797138/summary.csv) adds Gaussian
noise to the two unnormalised moments. We use the noise variance of
41 independent channels at 5 km/s spacing from −100 to +100 km/s.
The symmetric interval makes the two noise terms independent. The RMS
of the first-moment error is √3500 km/s times that of the integrated
brightness error. This describes the noise only. We use the full signal
moments and do not truncate or mask a spectrum. The spatial kernel
acts on white noise, giving a correlation of 0.25 at one beam FWHM.
Peak S/N means the maximum noiseless integrated brightness divided by
the RMS error per pixel in that map. These choices are illustrative.
No survey calibration or observed velocities enter the calculation.

For every trial we estimate the angles again from signed brightness.
We require positive eigenvalues, inclination from 20° to 80° and at
least five usable rings. We use signed flux and unnormalised velocity
moments in the ring fit. For predicting the velocity maps only, we
clip the measured brightness at zero and use this as the source before
applying the beam. This introduces extra smoothing and a positive
background in faint regions. We did not tune a deconvolution on the
noisy realizations.

Each beam has eight directions and 128 independent noise draws per
direction. The same draws scale with S/N and enter three velocity
fields on the same gas distribution. In addition to the FIRE gas
velocity we assign each cell the circular speed predicted by the
total Newtonian field or QUMOND at its true cylindrical radius.
The controls test recovery of ideal circular motions. They omit
the pressure support and other departures from circular orbits in
the evolved gas. They use the same underlying circular curves as
the fitter. The first attempt (1797133) failed during map validation
because a cell coordinate replaced a pixel coordinate. After correcting
it we verified the maps against 1797123 and reproduced the noiseless
ring errors before adding noise.

## Matched accelerations versus full rotation curves

[Grammar 1797146](results/rar_p2_firepairnoise_1797146/calibration.csv)
regenerated every usable noisy measurement and checked the difference
of the two full RMS errors for each velocity source against 1797138.
For positive speeds and supported rings we measure
D = 2 log₁₀(Vouter/Vinner) + log₁₀(Rinner/Router).
The eight pairs have |Δ log₁₀ gbar| ≤ 0.03 on each of three meshes
and separations of at least 2 kpc. For a group of pairs, we compare
RMS errors in D only if all pairs are available. This gives one
ordering per trial without assuming statistically independent pairs.
We infer no significance from which RMS is smaller.

![Relative RMS performance in simulated observations](results/rar_p2_firepairplot_1797156/pairs.png)

[Figure PDF](results/rar_p2_firepairplot_1797156/pairs.pdf).
Solid curves show the results for the three outer pairs. The dashed
curve uses the full velocity profile of the simulated gas.
[Grammar 1797156](results/rar_p2_firepairplot_1797156/rates.csv)
checked all counts from the raw paired draws. Entries give the
percentage of usable cases in which QUMOND lies closer.

| Beam (kpc) | Peak S/N | FIRE gas, full | FIRE gas, outer | Newtonian circular, outer | QUMOND circular, outer |
|---:|---:|---:|---:|---:|---:|
| 1 | 10 | 21.6 | 45.5 | 44.5 | 56.9 |
| 1 | 30 | 8.0 | 31.3 | 28.6 | 69.4 |
| 1 | 100 | 0.6 | 6.7 | 4.2 | 97.3 |
| 2 | 10 | 28.3 | 47.5 | 47.2 | 59.5 |
| 2 | 30 | 11.7 | 35.4 | 31.4 | 71.7 |
| 2 | 100 | 0.8 | 8.3 | 3.8 | 97.2 |

Each row starts with 1,024 trials. At peak S/N 10 the full and outer
gas comparisons use 906 and 898 cases for the 1 kpc beam, 785 and 777
for 2 kpc. The QUMOND outer control loses one further case at 2 kpc.
At S/N 30 the counts are 1,024 and 1,021 for the two beams. At S/N 100
all cases pass. These are simulated views with repeated noise.
In the 1 kpc, S/N 30 full comparison, 66 of the 82 gas cases favouring
QUMOND come from only two viewing angles (45° and 225°). None of
the corresponding Newtonian circular controls favours QUMOND.

## The sign test overstates the evidence if the pairs are counted independently

With the QUMOND circular input, a 1 kpc beam and S/N 30, all three
measured differences are negative in 307/1,024 cases (30.0%).
Multiplying the three empirical sign frequencies within each direction
and averaging over directions predicts only 7.4%. At S/N 100 the
corresponding comparison is 139/1,024 (13.6%) versus 1.2%.
By contrast only 28/1,024 (2.7%) of the latter trials have a smaller
outer RMS for the Newtonian model. A slightly negative measurement
can still lie closer to QUMOND. Shared radii, a common geometry and
correlated noise all link the signs. A count of negative differences
loses information about their magnitudes.

The contrast concerns one selected ΛCDM galaxy at fixed baryonic
mass and a 20 kpc mass aperture. The circular inputs are recovery
controls, not self-consistent QUMOND gas dynamics. The results cannot
set a universal S/N cut. A prospective comparison must select pairs
without looking at their velocities, propagate mass uncertainties and
use the joint distribution of the contrasts. The study of the outer
mass distribution and the independent cosmological zooms address
separate limitations.
