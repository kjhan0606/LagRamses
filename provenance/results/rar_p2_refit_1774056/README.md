> **Correction, 2026-12-19:** The original two-model scoring code marginalized the model axis and then compared the stellar-prior axis. All QUMOND-versus-NFW selection rates and thresholds in this historical record are invalid. The generated spectral likelihood arrays remain available for recomputation with the corrected model axis. The endpoint recovery diagnostics are separate from the mislabeled selection statistic. See the [corrected axis audit](../rar_p2_axis_audit_1778429/README.md).

# Can the spectral data constrain curvature with two free speed parameters?

Each of six DR1 pilot galaxies contributes three or four radial samples.
For every reference draw we subtracted its fitted straight line from the
intrinsic circular speeds. We added a line with two free endpoint speeds,
then computed gas streaming, beam convolution and six odd spectral weights
per ring. The two gravity models use the same uniform integration bounds
but infer the endpoints separately. We pooled the training endpoint
distributions and expanded their 0.5 to 99.5 percentile intervals by
10 km/s, with a common lower bound for positivity. The priors therefore
depend on the reference models. The likelihood integrates over sign,
endpoint speeds, the shared distance draws in each group and an equal
mixture of the two stellar prescriptions. Real velocities stayed blind.

The original mocks use unmodified QUMOND or NFW curves from 768 disjoint
draws. The straight controls use their fitted lines at the same radii
with identical noise. The source label for a straight line only identifies
which model supplied the trend. It does not identify a true gravity law.
The [audit](../rar_p2_fit_check_1774057) reproduced all 96 count rows.

| Stellar inputs | Endpoint pairs per reference draw | Correct original | QUMOND choice on straight controls |
|---|---:|---:|---:|
| Constant SFR | 2 | 53.1% | 13.4% |
| Constant SFR | 4 | 51.9% | 11.8% |
| Formed mass | 2 | 48.8% | 11.1% |
| Formed mass | 4 | 47.3% | 9.1% |

Each fraction averages 768 surveys per source. At four pairs the classifier
chose QUMOND in 554/768 QUMOND and 525/768 NFW constant SFR surveys.
With formed mass inputs these counts were 273 and 315. Doubling the
integration density changed 6.25% and 9.05% of original decisions.
The straight inputs regularly favor NFW. Neither convergence of individual
decisions nor reliable discrimination of the two models is established.

The recovery check used each galaxy separately and the correct family
and stellar prescription. Across the 24 combinations the median absolute
errors had medians of 2.81 and 1.92 km/s at inner and outer endpoints.
Nominal 90% intervals covered 85.9% and 87.1% at the median. The smallest
median effective sample size was 5.9 out of 3072. This limits precision
even with known input physics. No galaxy selection should use these scores.

Grammar 1774049 produced the spectral library. Check 1774052 rejected
the initial classification table because subtraction indexed the mock
axis. Revision 6a4037ac used the model axis and verified the 768-element
output. Job 1774056 reproduced the five original group likelihood arrays
to absolute tolerance 1e-9 and the recovery table byte for byte. Only its
corrected counts appear here. Both NPZ files remain in the Grammar output
directory /gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_refit_1774056.
