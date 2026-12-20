# Why the two parents start with different gas peaks

The [initial catalogues](peak_associations_2026-12-21.md) differ before
either run evolves. The choice of transfer function explains the low
density correlation in this realization. Both runs use the same white
noise in a periodic box of side 100 comoving Mpc/h at z = 99. The QUMOND
run starts with a baryon-only GR transfer on a Λ background. This
prescription does not predict the perturbations of a relativistic MOND
theory. This test concerns the gas in the two parents only.

## Which wavelengths matter?

[Grammar 1798583](results/peak_signed_budget_1798583/summary.json) used
[the reconstruction](tools/peak_signed_budget.py) at d747f1b9. We
verified the random draw against the stored noise and checked both
sets of input files against the originals. We applied each signed
transfer to that draw and summed the three velocity components before
normalizing the dot product. We dropped the mean and the three Nyquist
planes of the 256³ mesh. Those planes carry 0.226 per cent of the ΛCDM
density variance. The full density correlation is 0.082751.

Let r denote the normalized dot product and u its value when the
transfers have the same sign at each wavenumber. For this common noise
field, 1 − u equals half the squared distance between the two unit
vectors of Fourier magnitudes. The remaining loss u − r equals twice
the normalized absolute cross power in modes of opposite sign.

| Field | File r on included modes | Predicted r | u | 1 − u | u − r |
|---|---:|---:|---:|---:|---:|
| Gas density contrast | 0.082845 | 0.082845 | 0.149378 | 0.850622 | 0.066533 |
| Peculiar velocity | 0.609560 | 0.609560 | 0.758100 | 0.241900 | 0.148539 |

In [the first band](results/peak_signed_budget_1798583/bands.csv),
1 ≤ kL/(2π) < 4, wavelengths exceed 25 comoving Mpc/h. These modes
supply 99.39 per cent of the density variance in the QUMOND input
and 3.07 per cent in ΛCDM. Their contribution to r is +0.086743.
The next band contributes −0.003885. A constant positive rescaling
leaves both normalized spectra unchanged.

## Counts and locations respond differently

We kept every Fourier magnitude fixed and exchanged only the signs of
the density transfers. We used the [same peak finder](tools/peak_z9_peaks.py)
throughout. It averages 33 cells within two grid spacings and looks for
maxima above the mean in a 9³ window. The sign swaps are diagnostic
fields. They do not define alternative cosmologies.

| Magnitudes | Own signs | Other signs | Same cell | Unique pairs within four cells |
|---|---:|---:|---:|---:|
| QUMOND input | 9 | 9 | 0 | 0 |
| ΛCDM input | 10,110 | 10,122 | 1 | 1,076 |

Each pair must have exactly one candidate in each direction. The
[positions](results/peak_signed_budget_1798583/swaps.npz) refer to the
restricted lattice. The full files have 9 and 10,082 peaks, with 9 and
9,559 exact matches to their respective reconstructions. Treat the
abundance contrast and the location of a particular maximum separately.
A shared seed alone cannot identify a matched galaxy. Use gas tracers
and compare the initial regions before interpreting a zoom pair.

## How much precision survives storage?

[Grammar 1798607](results/peak_transfer_precision_1798607/summary.json)
used [2986c59c](tools/peak_transfer_precision.py). We filled the omitted
modes with the measured coefficients of each mean-subtracted field,
transformed to real space in float64, rounded once to float32, then
transformed back in float64. All comparisons exclude the same modes
as above. The test independently reproduced the original band
correlations to within 1e−10. We also formed the comoving velocity
divergence in Fourier space with i k · v.

| Field and band in kL/(2π) | Predicted r | After rounding | File r | QUMOND file power / prediction |
|---|---:|---:|---:|---:|
| Velocity, 64 to below 128 | −0.49032 | −0.48222 | −0.48212 | 1.034 |
| Velocity, 128 and above | −0.55886 | −0.39646 | −0.39565 | 1.995 |
| Divergence, 128 and above | −0.56417 | −0.48009 | −0.47955 | 1.384 |
| Divergence, all included modes | 0.08246 | 0.08246 | 0.08246 | 1.000 |

The last radial band consists of grid corners outside the inscribed
Nyquist sphere. It accounts for only 3.11e−16 of the predicted QUMOND
velocity variance. Here the file error has 0.997 times the predicted
rms signal and rounding alone gives 0.992. The round trip explains
the scale of the excess power and loss of correlation. It does not
reproduce individual rounding errors or all details of the writer.
Across all included modes the relative rms errors in the QUMOND
velocity and divergence are 4.11e−8 and 1.35e−6. The bulk velocity
correlates much more strongly than the compression of the gas.

Use [band errors](results/peak_transfer_precision_1798607/precision.csv)
when interpreting short wavelengths. For this grid, avoid inferring a
physical velocity decorrelation from the last band. The small integrated
errors do not establish convergence of evolved structures. Both jobs
read existing data and wrote no snapshots or backups.
