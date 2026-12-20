# How much does disc inclination affect the NGC 5105 comparison?

The predicted difference in rotation curve slope can be difficult to
distinguish from a radial change in inclination. Under one set of mock
observing conditions, a test that assumes the image orientation everywhere
identifies QUMOND in 26.6% of spectra generated with dark haloes.
The test aims for 5%. Allowing the orientation to vary restores the
false positive rate to 4.7% and reduces the detection rate to 49.6%.

These are synthetic observations of one previously selected image.
NGC 5105 belongs to the [earlier imaging subset](results/wallaby_dr2h_paper2_frame/README.md)
and fails the [0.03 dex acceleration criterion](outer_speed_2026-12-21.md).
We did not open the target's observed spectra or velocity maps.
The forecasts cannot determine which gravity model describes this galaxy.

![Power and false positive probability for the two dark halo profiles and their equal mixture](results/rar_m12_power_1799065/power.png)

## How the test works

We followed the [spectral analysis plan](fire_ngc5105_spectra_plan_2026-12-21.md).
The two halo predictions add the dark matter force from m12r or m12z
to the Newtonian field of the observed baryons. We used the same
[18 discs and 512³ QUMOND fields](fire_ngc5105_2026-12-21.md) and
applied no adjustment to the velocities. This experiment tests full
spectral information, including the normalization of the rotation curve.
It does not isolate local features at fixed baryonic acceleration.

[Grammar 1799054](results/rar_m12_spectra_1799054/report.json) generated
1,458 spectra using the measured H I integrated brightness, a 12.01 by
11.99 arcsec beam and 2.027 mJy per beam rms per channel. Each spectrum
covers both sides of eight radii from 40 to 68 arcsec. Each side
combines eleven rays. We grouped 153 channels of 3.946 km/s into
51 triplets. The noise model includes the beam autocorrelation and
the covariance of Hanning-smoothed channels. The first moments from
the original channels reproduced all 54 reference profiles to better
than 10⁻⁸ km/s. The observed image already includes beam smoothing.
Applying the beam again makes the forecast conditional on this choice.

We fixed the position angle and varied the projected axis ratio
q = cos i about 0.7020. At 40 and 68 arcsec we added −0.05, 0 or
+0.05, with linear interpolation in ring radius and constant shifts
outside. We inverted the projection at each pixel. We held the
intrinsic force profiles and sky brightness fixed. Thus this tests
projection errors without modelling a self-consistent warped disc.

[Grammar 1799065](results/rar_m12_power_1799065/rates.csv) compared
Gaussian likelihoods after averaging over equally weighted discs,
orientations and dispersions of 7, 10 and 13 km/s. In this table the
two haloes also have equal weight. We calibrated each threshold on
8,192 simulated halo spectra and used fresh samples of 8,192 for each
column. The figure shows 95% Wilson intervals conditional on the
calibrated thresholds. All probabilities describe the assumed grid.

| True orientation | Fitted orientation | QUMOND identified when true | Halo mistaken for QUMOND |
|---|---|---:|---:|
| Fixed | Fixed | 91.5% | 5.4% |
| Constant shift | Constant shift | 83.1% | 4.9% |
| Separate shifts | Separate shifts | 49.6% | 4.7% |
| Separate shifts | Fixed | 71.5% | 26.6% |

Selecting only 40, 48, 60 and 68 arcsec reduces the spatial covariance
condition number from 27,946 to 6.30. With separate shifts in both the
data and the fit, power becomes 46.6% and the false positive rate is
4.7%. Ignoring the shifts gives a false positive rate of 23.9%.
The result also depends on which dark profiles we include. Calibrating
with m12r alone and testing on m12z raises the false positive rate to
17.7% even with variable inclination. Reversing the two gives 13.1%.

## How a different orientation can match the spectra

At 47.2 Mpc with M/L = 0.5, nominal gas mass and dispersion 10 km/s,
the [noise-weighted distance](results/rar_m12_power_1799065/closest.csv)
from the QUMOND spectrum to the m12r and m12z spectra is 3.49 and
3.61, respectively. These are norms of the whitened differences between
specified predictions. Allowing the mass conversions and dispersion to
vary at the same distance gives 2.64 and 2.98. Allowing a radial change
in inclination as well gives 0.71 and 0.28. Both closest alternatives
increase the gas mass by 20% and lower q at 68 arcsec by 0.05 while
leaving q at 40 arcsec unchanged. The gravitational gas mass varies
at fixed H I brightness. The closest models use M/L = 0.3 for m12r
and 0.5 for m12z. This search illustrates a degeneracy for a specified
QUMOND spectrum. It does not estimate its frequency.

## Continuous orientations

We added this test after seeing the discrete results. [Grammar 1799079](results/rar_m12_tilt_1799079/sensitivity.csv)
reproduced all 1,458 whitened spectra, then generated 16,384 independent
spectra directly from the sky pixels. Job 1799073 had stopped during
import. Its replacement included the archived imaging code in the
module search path. We drew each endpoint shift independently and
uniformly on [−0.05, +0.05], corresponding to inclinations from
41.23 to 49.31 degrees for a thin disc. The remaining parameters have
the original discrete distributions. We used 4,096 new null draws
to calibrate each continuous fit, then 4,096 independent draws per
class to evaluate it. The first two rows use the original decision
thresholds unchanged.

| Fit to continuous draws | Power | False positive rate |
|---|---:|---:|
| Original fixed orientation | 76.7% | 20.1% |
| Original discrete shifts | 45.0% | 4.5% |
| Continuous shifts | 60.1% | 5.5% |
| Continuous shifts and 4° errors | 66.1% | 5.7% |
| Continuous shifts and 2° errors | 75.5% | 5.5% |
| Continuous shifts and 1° errors | 85.7% | 6.1% |

The last three rows include a hypothetical independent Gaussian
inclination measurement at each endpoint. Both have the quoted
standard deviation, with no common bias. We integrated the joint
likelihood over the two axis ratios with Gauss–Legendre quadrature.
The table uses nine nodes per dimension. Switching from five to nine
changed the rates by less than 0.4 percentage points. Individual scores
can be less stable. With 1° errors the [95th percentile](results/rar_m12_tilt_1799079/report.json)
of the absolute change in log likelihood ratio is 0.49. Each threshold
targets 5% on calibration data. The 6.1% measured with 1° errors
exceeds this target, so these estimates give no guarantee of 5% size
in a new survey.
The two endpoint measurements are hypothetical. An orientation
inferred from the same velocities cannot enter as independent data.

## Scope

Neither halo gives a population prior for ΛCDM. The archive uses
two unscaled FIRE-2 profiles with their aligned corrections. The
baryons did not evolve with these haloes. The QUMOND fields use a
uniform periodic grid, no external field and no molecular gas. The
mock spectra omit non-circular motion, brightness uncertainty,
selection effects, uncertainty in the systemic velocity and a
dynamical model for the tilt. Both the spectral response and the noise
covariance are assumptions. These calculations do not test AMR accuracy
or replace the paired hydrodynamic zooms with stellar and AGN feedback.

For an independent comparison, constrain the inclination at more than
one radius before using the rotation curve. Test the decision on haloes
absent from the calibration sample and propagate the uncertainty in
orientation even when the photometric position angle appears stable.
The gain for 2° precision is conditional on this image and halo pair.
It is not a universal target selection rule.
