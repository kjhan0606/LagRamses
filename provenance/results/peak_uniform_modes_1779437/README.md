# How much of the filtered zoom velocity comes from long wavelengths?

Grammar 1779437 used 456e318c. The [periodic parent](../peak_parent_music_1772889/)
and the zoom share their base noise. We evaluated the parent Fourier
series at the original site (210, 232, 191) plus the 343 zoom offsets.
For each mode we applied the exact discrete inner minus outer L14 filter
from the [velocity measurement](../peak_seed_velocity_1779313/). An
oblique cosine checks the phase and response against real-space summation.
There is no fitted amplitude, offset or rotation.

For a box of 100 comoving Mpc/h, integer wavevector norm at most 8
selects wavelengths of at least 12.5 comoving Mpc/h. The table gives
the norm of the projected minus measured velocity vectors divided by
the norm of the measured vectors across the 343 sites. Radii refer to
the common snapshot scale. Both fields here are initial conditions.

| Inner radius (pc) | Q through 8 | Q through 112 | LCDM through 8 | LCDM through 112 |
|---:|---:|---:|---:|---:|
| 365 | 0.257% | 0.233% | 99.990% | 100.201% |
| 729 | 0.203% | 0.163% | 99.992% | 100.245% |
| 1000 | 0.185% | 0.137% | 99.995% | 100.277% |

At 729 pc the longest modes through 8 give 0.99885 times the Q seed
RMS with a vector cosine of 0.9999986. In LCDM they give only 0.00331
times the RMS. Raising the cutoff to 112 gives 0.0779 in LCDM. This
projection uses one selected patch, so the modes need not be orthogonal
across the sites. The error is not a fraction of unexplained variance.

The [transfer integral](../peak_nested_transfer_1777908/mass.csv)
predicts RMS velocities of 0.00692 and 304.76 m/s for the nominal
8 minus 16 cell filter, averaged over random phases. The measured
values at 729 pc are 0.00466 and 303.50 m/s. Long modes alone can
reconstruct the coherent Q signal in this patch. Small spatial filters
do not guarantee a local origin. The [float32 bound](../peak_seed_precision_1779330/)
exceeds the measured Q residual, so the residual cannot resolve the
intrinsic short-wave signal. The [shifted coarse grid](../peak_seed_modes_1779433/)
is sensitive to cutoff. Use the uniform parent for this diagnostic.

This comparison concerns the adopted baryon-only GR transfer and the
LCDM transfer, before QUMOND acts. It neither establishes a prediction
of relativistic MOND nor measures a galaxy rotation curve.
