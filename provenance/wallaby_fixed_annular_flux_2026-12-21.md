# Sensitivity to unresolved H I emission at fixed integrated intensity

This analysis follows the [WALLABY mock tests](fire_wallaby_2026-12-20.md).
It fixes the flux within each half-beam annulus at every step.
The separate [unconstrained update](tools/rar_p2_beam.py) allows
the flux in these annuli to change and uses a different endpoint.

An angular brightness correction after beam convolution changes the
weight of a pixel but leaves its line profile intact. A change in
emission within the beam can change the profile as well. We asked how
much the inferred velocity contrast depends on this distinction.

[Grammar 1796683](results/rar_p2_subbeam_1796683/light.csv) starts
from the axisymmetric H I distribution in each of seven fields.
At every update we divide the measured intensity by the prediction
on the extraction mask and set the ratio to one elsewhere. We apply
the transpose of the beam and pixel response to the departure from
unity, with the beam normalized to unit integral. We multiply the
intrinsic emission by one plus this correction, then restore the
initial flux within each deprojected annulus of width half a beam.
The 24 negative pixels in J130235 receive zero intensity as in
1796469. The gravity, circular speeds, pressure support and geometry
remain fixed. Only the spatial weights of the emission change.

Let B denote beam convolution followed by pixel averaging, I the
intrinsic emission, S the local unit-integral spectrum and M the
measured nonnegative map. The conditional spectrum in each supported
pixel is M B(IS)/B(I). It integrates to M before spectral windowing.
The spatial sums of this operator agree with direct convolution for
three test fields. With no update we also recover the earlier line
library. We use one and four updates as sensitivity tests. The
images are not unique reconstructions of the gas distribution. The
procedure conditions on the observed mask and ignores correlations
between the mask, integrated intensity and spectral noise.

After four updates the fractional image residual before conditioning
fell in all seven fields. For J124350 the ratio of residual to observed
image norms fell from 0.254 to 0.110. With the same integrated intensity
in each supported pixel, this galaxy also showed the largest median
[noise-weighted spectral shift](results/rar_p2_subbeam_1796683/checks.csv).
The median ranged from 1.44 to 1.46 across gravity laws and stellar
priors. This is the norm of the whitened spectral difference across the
rings. It does not measure statistical significance. The maximum change
in response to a constant rotation speed was 0.0485 in units of the
axisymmetric response.

## Does unresolved emission change the inference?

[Grammar 1796703](results/rar_p2_beamfit_1796703/rates.csv) checks
the calibration scores and the original profile scores against 1796509.
The six-group comparison omits J103523, which shares a group with
J104016. We do not use any measured rotation speed or line profile.

We compare three ways to model the line profiles. The first uses
the observed map with the original profiles. The second uses the
Gaussian brightness correction from 1796509. The third assigns equal
weight to the original and four-update profiles independently in
each galaxy. The rotation sign, distance and other draws are still
unknown to the fit. We evaluate one gravity law for all six groups
at a time. Our score compares the full QUMOND to NFW contrast with
the quadratic approximation to the logarithm of the speed ratio.
This does not remove structure common to the two rotation curves.

For each stellar prior and each gravity law we reserve 1024 draws
for the templates, 512 for calibration and 512 for testing. The
one-update profiles enter neither the templates nor calibration.
For the mixture we also calculate a conservative threshold, taking
the largest 95th percentile (rank 488 of 512) over both gravity laws
and three calibration sets. The three sets use the original profiles
throughout, four updates throughout or independent choices between
these endpoints in each galaxy. All tests share the noise and signs
across brightness scenarios. The paired errors measure variation
across the test draws at fixed calibration.

For the withheld one-update profiles the table gives percentages for
constant SFR and formed stellar mass, respectively. A detection means
that the data favour the full contrast over the smooth one above the
calibrated threshold. A false positive uses a smooth input. We average
over the two input gravity laws in the first two columns and show
the NFW false positives separately in the third.

| Fit and calibration | Detection | False positive | False positive with NFW |
|---|---:|---:|---:|
| Fixed observed map | 45.02 / 38.67 | 3.22 / 4.49 | 4.30 / 6.05 |
| Gaussian correction | 51.46 / 42.09 | 4.39 / 4.49 | 4.69 / 5.86 |
| Mixture, random calibration | 45.12 / 43.16 | 3.42 / 4.49 | 3.71 / 4.30 |
| Mixture, conservative threshold | 38.57 / 34.08 | 2.34 / 2.83 | 2.34 / 2.54 |

For four updates the Gaussian correction gives 9.18 / 8.98 per cent
false positives for NFW and 2.93 / 2.93 per cent for QUMOND. The
conservative mixture gives 3.52 / 3.91 per cent for NFW and
1.95 / 2.54 per cent for QUMOND. The difference between labels can
disappear in a single average. With the one-update profiles and the
conservative threshold, omitting the pilot J124433 gives 34.67 /
35.35 per cent detection and 2.34 / 3.32 per cent false positives.

[Bootstrap intervals](results/rar_p2_ringflux_1796721/intervals.csv)
use 2000 pairs of independent resamples of calibration and test
surveys. We resample a survey index jointly across labels and fits
to preserve shared draws. We recompute the threshold in each resample.
The intervals quantify Monte Carlo error for the fixed fields, template
bank and assumed noise. They cannot establish a rate for the galaxy
population.

![Spectral contrast in six groups](results/rar_p2_ringflux_1796721/beam.png)

[PDF figure](results/rar_p2_ringflux_1796721/beam.pdf). Numbers beside
the fit names give the update count in the injected profiles. The
mixture uses the conservative threshold. Points show rates averaged
over the two gravity labels. Lines span the 2.5th and 97.5th percentiles.

With the withheld profiles the conservative mixture gives 95 per cent
intervals of 30.37–48.24 and 26.66–42.09 per cent for detection.
For false positives they are 1.07–4.10 and 1.56–4.30 per cent.
The increase in detection from zero to one update is only 1.56 and
1.95 percentage points. The paired intervals are 0.39–3.61 and
1.07–4.20 points. The loss of sensitivity from the conservative cut
is larger. A null result at this sensitivity would be weak evidence
against the full contrast. These calculations compare a prescribed
halo distribution with a QUMOND solution. They do not test the full
range of cosmological halo responses to baryons.

The compact archives include code, inputs by hash and summary tables.
The full arrays remain under the corresponding job directories in
`/gpfs/kjhan/RAR_QUMOND/analysis`. The column names with the prefix
`guard_` in 1796703 refer to the conservative threshold. The
`power_shift` and `false_shift` columns in that table use the random
calibration for the mixture. The bootstrap table uses the conservative
threshold for the mixture throughout.
