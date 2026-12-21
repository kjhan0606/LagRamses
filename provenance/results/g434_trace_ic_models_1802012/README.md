# Initial gas density and velocity in the revised Group 434 zoom

Grammar job 1802012 compared the baryon fields of the [two z = 99 initial conditions](../g434_seed_pair_1802010/) within the same 2,196 traced parent cells. Each parent contributes 4,096 finest cells. All 8,994,816 fine cells receive equal volume weight. We subtract the regional mean separately in each model. The speed statistic is the root mean square magnitude of the three-component peculiar velocity after regional bulk subtraction.

| Quantity | ΛCDM | Baryon-only QUMOND input | QUMOND / ΛCDM | Cross-model correlation |
| --- | ---: | ---: | ---: | ---: |
| RMS gas density contrast | 0.0900137 | 3.95068e-6 | 4.38898e-5 | −0.03857 |
| RMS peculiar velocity (km/s) | 7.78192 | 0.0193927 | 0.00249202 | −0.80526 |

Removing the mean of each parent cell separately gives density and velocity ratios of 5.50e-6 and 0.001168. The initial perturbations differ in scale dependence as well as normalization. Even with a shared noise realization, the local gas fields need not correlate positively when the cosmologies use different transfer functions and the local means are removed. The QUMOND setup uses the phenomenological baryon-only GR transfer function. This calculation measures the inputs before either gravity solver advances the gas. It does not measure the force-law response or rotation of a formed galaxy. These are field RMS amplitudes in a selected finite volume, not Fourier power ratios.

Input field manifests resolve relative to the original working directories. The small archived artifacts reproduce the summary checksum locally.
