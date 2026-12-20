# Can line shapes change at fixed integrated H I intensity?

We varied how gas at different projected velocities contributes to
each beam. We kept the gas pressure, gravitational field, velocity
field, projected geometry and instrumental response fixed. No target
spectrum or observed velocity map entered this calculation.

Let B convolve a trial emissivity I with the beam and average over
subpixels. Let D be the nonnegative measured intensity after the
catalogue flux correction. On the same pixels as before we calculate
r = D / B(I), extending r by one elsewhere. Each update multiplies I
by one plus the transpose of B applied to r − 1, scaled by the
number of subpixels per pixel. Thus unmeasured pixels contribute
zero correction. We start with the original radial profile and
stop at 0, 1 and 8 updates. At each stop we apply r to the resulting
line profiles *after* convolution. This final normalization gives
the same D at every selected pixel in all three cases. It also keeps
the response to a uniform velocity offset fixed. The successive
mixtures probe sensitivity to the origin of photons within the beam.
They do not estimate an intrinsic gas density or its uncertainty.

Unlike the [annular constraint](results/rar_p2_subbeam_1796683/light.csv),
we allow the total emission in each intrinsic half-beam annulus to vary.
[Grammar 1796686](results/rar_p2_beam_1796686/mixtures.csv) checked all
operators against direct convolution. The zero-update spectra reproduced
1796478 within 1.5e−13 in the archived projections. For constant SFR the
[median distances](results/rar_p2_beam_1796686/checks.csv) between the
eight-update spectra and the zero-update spectra in whitened coordinates
reach 2.38 for QUMOND and 2.27 for NFW in J124350. J130235 gives only
0.45 and 0.43 despite the large error before normalization.

We applied the fits and thresholds from Grammar 1796703 without changing
their nuisance parameters or the split between template, calibration and
test samples. The first fit assumes the projected image with the original
local profile. The second varies the flux between the radial model and
the image using a Gaussian coefficient. The third assigns equal weight
to two local profiles in each galaxy, with zero and four updates under
the annular constraint. The new libraries for one and eight updates supply only test signals. The noise, rotation signs and
latent draws match across tests. These are new perturbations of the same
seven targets, so the experiment cannot validate performance on a new
galaxy sample.

The primary comparison includes six galaxies in different groups.
The physical and smooth calculations share the geometric mean of the
two speeds. The smooth version uses only the quadratic radial part
of the log speed ratio. Detection here means that the spectra require
the remaining structure in this ratio. This statistic does not test
whether the measured velocity field favours one theory of gravity.

To estimate Monte Carlo uncertainty, we resampled 512 calibration
surveys and 512 test surveys separately with replacement 2000 times.
We recomputed the more conservative of the two gravity thresholds
each time. We used the same draw indices across injected gravity
labels and treatments. The percentile intervals condition on the
template library, geometry, noise prescription and targets. They do
not describe the sampling uncertainty of a galaxy population.


## What the separate gravity labels reveal

[Grammar 1796717](results/rar_p2_freehi_1796717/rates.csv) reproduced
the zero-update rates and thresholds for all five sample definitions.
For the two-profile fit we report both thresholds. The first draws
one of the profiles independently for each galaxy during calibration.
The second also requires the threshold to pass calibration on surveys
made entirely from either endpoint, as in the
[fixed annular flux comparison](wallaby_fixed_annular_flux_2026-12-21.md).
The figure below uses this second, more conservative choice.

![Detection and false positives by gravity label](results/rar_p2_higuard_1796735/beam.png)

Rates are percentages for the primary six fields, with constant SFR
first and formed mass second. Each gravity label has 512 test surveys.
The nominal false-positive rate is 5 per cent.

| Two-profile fit | QUMOND false positives | NFW false positives | Mean detection |
|---|---:|---:|---:|
| Conservative, zero updates | 2.93 / 3.71 | 1.76 / 2.54 | 37.01 / 32.13 |
| Conservative, one update | 1.95 / 2.15 | 3.52 / 3.71 | 38.28 / 34.67 |
| Conservative, eight updates | 0.78 / 0.78 | 10.55 / 11.72 | 42.77 / 39.26 |
| Random mixture, eight updates | 1.56 / 1.37 | 13.67 / 17.58 | 48.34 / 45.70 |

For the conservative fit, [Grammar 1796735](results/rar_p2_higuard_1796735/bands.csv)
gives 95% intervals of 6.05–15.82 and 8.59–17.00 per cent for the
NFW false-positive rates after eight updates. Even the lower endpoints
exceed the nominal 5 per cent in this particular stress test. At a
[single update](results/rar_p2_higuard_1796735/normalization.csv),
removing the annular constraint changes the mean false-positive rate
by only +0.39 and +0.10 percentage points. The two-profile fit is
sensitive to the larger perturbation. The experiment does not give
a probability that this perturbation occurs in the observed galaxies.

With the random mixture the [95% Monte Carlo intervals](results/rar_p2_freehifig_1796730/bands.csv)
for the NFW false-positive rates at eight updates are 9.77–19.14
and 12.30–22.85 per cent. [Paired decisions](results/rar_p2_freehifig_1796730/paired.csv)
also show why the averaged detection rate is misleading. Detection
falls from 41.99 to 20.70 per cent for QUMOND under constant SFR,
while it rises from 46.09 to 75.98 per cent for NFW. About one
quarter of all decisions on the physical injections change.

Dropping J130235 still gives conservative NFW false-positive rates
of 9.38 and 12.11 per cent at eight updates. Omitting the pilot
J124433 gives 14.65 and 18.95 per cent. The effect cannot be
attributed solely to either galaxy. The comparison at eight updates
changes both the number of updates and the annular constraint relative
to the four-update library. Only the one-update comparison isolates
the effect of the annular normalization.

The measured moment-zero image alone does not establish how much
emission at each velocity enters one beam. Before applying a structure
threshold to target spectra, test the range of intrinsic emissivities
against independent higher-resolution H I data or a physical forward
model. Avoid interpreting extra detections as stronger gravity
discrimination if smooth controls also produce more detections.
In particular, NFW here is a prescribed halo. A comparison with
hydrodynamic ΛCDM zooms remains necessary.

The per-draw arrays remain under the corresponding Grammar job
directories in `/gpfs/kjhan/RAR_QUMOND/analysis`. The local manifests
cover the compact archives. The full manifests also cover the arrays.
