# Time sampling and local shear in Group 480

Grammar 1760654 at 196563a0 used the [two matched threshold histories](../g480_threshold_1759618/README.md). All 13 clocks agree exactly. The [local shear](../g480_local_shear_1760631/README.md) stacks the symmetric trace-free gradient on each L9 octet of L10 blocks. Each of the 11 interior samples is held out once. Interpolate the tensor entries in expansion factor a between the neighbouring retained samples. The p = 2 sensitivity test divides each input by a² before interpolation and restores a² at the requested epoch. This is an assumed amplitude trend. The default uses p = 0. The [code](../../tools/g480_shear_clock.py) tests both transformations, exact endpoints and rejection of extrapolation.

[Individual omissions](omissions.csv) report the relative norm of the reconstruction error, its fitted amplitude and residual after fitting. [Paired omissions](comparison.csv) use the norm of the true threshold-eight tensor as denominator for all three differences. Compare the true threshold-four minus threshold-eight contrast with two replacements. First interpolate the threshold-four series alone. Then interpolate both. The shift column gives the norm of the change in the latter contrast divided by the norm of the true contrast. Correlation is the uncentred cosine of the two interpolation errors.

| Selection | Held-out step | True contrast | Interpolate control | Interpolate both | Error cosine |
|---|---:|---:|---:|---:|---:|
| Virial intersection | 1 | 2.7934% | 7.6317% | 1.3941% | 0.947885 |
| Virial intersection | 11 | 2.3104% | 7.9402% | 1.7723% | 0.967126 |
| Inner union | 1 | 0.1337% | 8.9033% | 0.0519% | 0.999905 |
| Inner union | 11 | 0.0594% | 8.5981% | 0.0586% | 0.999992 |

At inner step 11 the paired reconstruction nearly reproduces the norm, but the change in the contrast tensor still has 58.5% of its true norm. The one-sided result changes from 8.5981% to 8.6038% with the a² trend. A smooth amplitude correction alone cannot recover the omitted shear pattern here.

All rows above use p = 0. The omitted epoch doubles the ordinary interval. These tests cannot assign an error bar to the L12 comparison. Keep exact clock matches separate. The original same-clock threshold results require no correction. Grammar 1760655 will also test the actual L12 brackets once the series passes its checks. For its fine_linear_vs_scaled rows the two contrasts use p = 0 and p = 2 on L12 only, with shift relative to the first and correlation between the two contrast tensors.

Verify retained files with `sha256sum -c artifacts.sha256`. The parent manifest uses the original run directories and staged labels.
