# Paired Group 480 DMO forces through coarse step 12

Compare [L11](../g480_series_1759522/README.md) and [L12](../g480_series_1759575/README.md) on common L10 initial mass labels. All 13 scale factors agree within 32 relative double precision epsilons. The final offset is 1.42 × 10⁻¹⁶. Printed code times agree. The direct comparisons include both endpoints. Initial mass resolution, short modes and allowed mesh depth change together. These are sensitivity measurements with L11 as denominator.

| Parent selection | Internal acceleration RMS, start → end | Local shear RMS, start → end | Integrated internal difference | Integrated shear difference |
|---|---|---|---|---|
| Virial intersection | 0.815 → 0.773% | 11.02 → 10.28% | 0.483% | 6.10% |
| Inner union | 1.570 → 1.475% | 13.71 → 12.17% | 0.932% | 7.34% |

[Direct measurements](g480_drift_1760669/drift.csv) subtract the regional mean for vectors. Local shear uses the symmetric trace-free gradient in L9 octets. Excluding octets with coarse or fallback visits at the last epoch leaves 10.63% and 12.23% shear differences. The [minimum eigenvector angles](g480_axes_1761370/axes.csv) have final medians of 2.13 and 2.75 degrees over all octets, with 102 of 9360 and 9 of 384 above 30 degrees. See the [selection rules](../g480_axes_1761357/README.md).

[Integrated estimates](g480_impulse_1760759/impulse.csv) use the norm of the trapezoidal integral of the difference divided by the norm of the integrated L11 quantity. The shear difference retains 57.6% and 58.2% of the integrated norm of the instantaneous differences. The vector equivalents are 61.4% and 62.8%. Thus cancellation is partial. Switching between left and right sampling changes the integrated shear vector by 1.16% and 1.33% of the L11 trapezoidal norm. This sensitivity statistic does not bound the error. Direct post-kick velocity comparisons require the synchronized L12 run. No result here measures a late-time disk or distinguishes gravity laws.

Additional controls include [interpolation](g480_match_1759576/paired.csv), [sensitivity](g480_sensitivity_1760332/history.csv), [local shear](g480_local_shear_1760632/history.csv) and [clock comparisons](g480_shear_clock_1760655/comparison.csv). Use direct clock matching for the table above. Each subdirectory retains the script, revision and hashes for its Grammar job. Verify each with `sha256sum -c artifacts.sha256`.
