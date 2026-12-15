# Synthetic velocity recovery in UGC 07524

Grammar job 1753861 used [revision 51a22b2](https://github.com/kjhan0606/LagRamses/tree/51a22b23d7bed33e7714b422ee37b9e247251fa9)
and the ten [UGC 07524 pairs](../sparc_beams_1753847/products/pairs.csv)
in file order. The calculation uses only the ring radii, distance and
inclination. The tracer, beam and velocity perturbations are synthetic.
The response measures the recoverability of a specific velocity pattern.
It does not measure the ratio of observed to predicted acceleration.

## Experiment

On each set of six radii the injected velocity profile B has samples
proportional to the quadratic-removing contrast weights w, normalized
to unit maximum absolute sample. Gaussian radial basis functions
interpolate these values with a common standard deviation of 0.35
or 0.70 times the median within-triplet step. The measured gain is
the ratio of w applied to the fitted speed perturbations to w applied
to the input B. We use velocity units throughout, without a logarithm
or a square. Other radial patterns can give different gains.

For a thin flat disc at 46 degrees and 4.74 Mpc we convolve tracer
intensity and intensity times projected velocity separately with a
circular Gaussian. At each azimuth we divide the two integrals before
fitting the cosine coefficient with uniform angular weights. The
common sine of inclination cancels. Trial intensities are constant,
exp(-R/4 kpc), and that exponential times (1 + 0.5 cos θ).
We test zero, 10 and 30 arcsec FWHM. The 30 arcsec choice follows
the [source audit](../sparc_beam_inputs/README.md). We use an ideal
centroid and do not emulate the published rotation curve extraction.

## Flow ambiguity

With azimuth θ measured from the major axis, write u = cos θ and
v = sin θ. For the same B the projected circular signal is B u,
a tangential m=1 perturbation gives B u², and tangential and radial
m=2 perturbations give B u cos(2θ) and B v sin(2θ), respectively.
The latter two sum to B u pointwise. Equal-amplitude streaming with
this choice of phases therefore reproduces the full projected
perturbation even after any common tracer weighting and convolution.
This is a kinematic construction. It does not establish that the
galaxy supports such a flow dynamically. A physical constraint on
the relative amplitudes or phases is needed to break this ambiguity.

At zero beam width the recovered gains must equal 1, 0, 0.5 and
0.5 respectively. The m=1 term also cancels at finite width for
either symmetric intensity model. We check both identities and
the pointwise projected sum after convolution. Doubling the beam
sampling from three to six intervals per sigma and the number of
azimuths from 32 to 64 must shift each gain by less than 0.001.
The beam is truncated at five sigma along each sky axis.

## Results

The [ranges](products/summary.csv) span three synthetic intensity
profiles and both basis widths. The [individual tests](products/transfer.csv)
use eight adjacent-ring pairs and two pairs at double stride. The latter
share the inner triplet. Their intrinsic baryonic contrast floors are
smaller, so improved velocity transfer alone cannot select a target.

| Angular FWHM | Adjacent rings | Double stride |
| --- | ---: | ---: |
| 10 arcsec | 63.9 to 75.7 per cent | 88.7 to 92.3 per cent |
| 30 arcsec | 7.7 to 15.5 per cent | 39.8 to 51.6 per cent |

The absolute gain from the m=1 injection stays below 0.00081 in these
ideal full rings. The maximum change across quadrature choices is below
0.00000032. Missing sectors and measured gas structure could change
the cancellation. Comparing gravity models requires propagating each
actual velocity field through the same extraction and fitting the
allowed noncircular flows.
