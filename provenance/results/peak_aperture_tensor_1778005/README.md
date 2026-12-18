# Why the monopole and vector responses differ

Grammar 1778005 reads the same QUMOND and baryon-only Newtonian
snapshots as the [matched control](../peak_force_control_diagnostic_1777950/).
For each of the same 343 centres at each radius, we compute the nine
components of the weighted acceleration gradient. Our sign convention
makes inward compression positive. In cell coordinates the matrix is

    T_ij = sum [(g_i − mean g_i) ∂_j W] / (π R²)

where W = (1 − r²/R²)³ inside the sphere and zero outside. T has units
of acceleration. Its trace reproduces the archived scalar flux at
every position for both analytic and centred window derivatives within
a relative tolerance of 1e−9. The constant vector has no effect.

We split T into tr(T) I/3, the symmetric traceless part and the
antisymmetric part. Their squared Frobenius norms add pointwise.
The table uses ratios of rms norms across positions. The last column
shows the 10th to 90th percentile of individual ratios at 0.729 kpc.

| Component | Q/N at 0.729 kpc | Q/N at 1.458 kpc | Spatial range |
|---|---:|---:|---:|
| Isotropic compression | 8.71682 | 8.71682 | 8.641–8.798 |
| Shear | 7.79952 | 7.79952 | 7.731–7.868 |
| Full matrix | 8.10697 | 8.10697 | 8.046–8.167 |

At 0.729 kpc the Newtonian squared norm divides into 32.28% compression
and 67.72% shear. The antisymmetric fraction is below 1e−14. These
weights apply to the **squared** response ratios. The shear pulls the
full ratio below the scalar flux ratio. Changing the window derivative
changes the three ratios by less than 4e−7 in absolute value.

The full ratio agrees closely with the separate [line comparison](../peak_common_increment_1777754/).
The two estimators use different spatial weights. The percentiles
describe overlapping windows in one early peak. They are not confidence
intervals, nor do they predict a universal enhancement for galaxies.
The runs share initial conditions and have evolved separately. The
analysis does not isolate a field imposed outside the zoom.

Job 1777990 stopped before Python because the runner expected an
unused argument. Revision 27a5c3e9 removed that argument for 1778005.
