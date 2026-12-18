# Mock H I first moments for WALLABY J100426−282638

Grammar 1778663 reproduced the three [intrinsic velocity tables](../rar_p2_j100426_shape_1778630/)
byte for byte. We used only the integrated intensity and channel count
images with the existing flag 4. The extraction uses the outer r-band
geometry and the nominal H I profile. Five fixed annuli contain 23, 60,
120, 148 and 206 supported pixels. The beam major axis is 30.10 arcsec.
We assumed a Gaussian line, constant dispersion of 7, 10 or 13 km/s,
pressure support from the smoothed H I gradient, a systemic offset
with standard deviation 5 km/s and an outer logarithmic speed slope
uniform between −0.2 and 0.2. No streaming speed required clipping.

We integrate the line through channels of width 3.923 km/s and apply
a Hanning response over a common half window of about 288 km/s.
The signed major-axis dipole uses the convolved first moment and a
fixed brightness normalization. Direct convolution checks the adjoint
at the first draw. Each covariance uses a corrected channel rms of
3.179 mJy/beam. The first assumes spatial correlations with the beam
width and independent channels. The second uses the autocorrelation
of the Gaussian beam and Hanning channel correlations. Both spatial
and spectral noise assumptions change together.

For each stellar prescription we split 1024 paired draws into 512
reference and 512 evaluation pairs. The likelihood averages over the
two stellar prescriptions and both signs of rotation for the galaxy.
Each evaluation forces a binary choice with equal model weights.
The table shows balanced accuracy across both generating models.
The ranges span the two generating stellar prescriptions.

| Noise model | All five, full | All five, local | Outer four, full | Outer four, local |
|---|---:|---:|---:|---:|
| Beam, independent channels | 77.5–77.6% | 50.6–52.1% | 77.1–77.6% | 51.0–51.8% |
| Beam autocorrelation, Hanning | 62.0–66.5% | 48.5–50.8% | 61.6–66.5% | 49.4–49.8% |

The local experiment removes a quadratic from the intrinsic QUMOND
minus NFW speed difference at fixed midpoint before the forward model.
For four rings we also zero the central difference before convolution
and drop the central measurement. The full four-ring experiment drops
only the measurement. For local contrasts even an ideal classifier
given the correct nuisance parameters and spin scores 50.8–51.6%
under the assumed Gaussian covariance. The empirical scores fluctuate
around chance. The full curves carry information on broader trends.

These figures apply to this first-moment estimator and conditional
source models. They cannot bound the information in a full spectral
cube. Channel covariance, partial flagging, distance and environment
remain unverified. We exclude this source from the independent test.
We did not access observed velocity maps, spectra or rotation curves.
