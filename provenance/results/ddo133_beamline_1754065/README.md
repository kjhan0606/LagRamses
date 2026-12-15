# DDO 133 spectral mixing and circular leakage

Grammar 1754065 used ea5b6c5. The [rotating-line calibration](../ddo133_rotline_1754039/README.md) defines the six rings, brightness scale, fixed geometry, velocity templates and paired corner noise. To the projected circular speed of each model we added its [third harmonic](../ddo133_mode_forecast_1753959/README.md) from the twofold force. The weak cases at this mass assignment have pattern speed (km/s/kpc) and damping pairs (0, 0.5), (5, 0.5), (10, 0.2), (10, 0.5). We used M/L 0.5, extended light, robust gas, the fine mesh and zero halo offsets. We held first-order streaming at zero and omitted higher orders. The comparison uses spherical NFW and DC14 haloes. It does not test the [allowed halo quadrupoles](../ddo133_bounded_1753977/README.md).

We interpolated each velocity coefficient linearly in radius with flat continuation. Each emitter contributes a Gaussian of dispersion 8 km/s. The positive robust H I map supplies relative weights within each five-sigma elliptical aperture. We normalize the mixed spectrum to the local integral in the target map. Because the tracer is already blurred, we tested both the full natural kernel and the additional covariance from robust to natural resolution. Neither reconstructs the intrinsic tracer. Job 1754056 failed a centroid check using equal optical velocity widths. With actual channel widths the independently weighted centroid agrees to 1e-6 km/s for every mixed spectrum. Only 1754065 supplies results.

| Kernel | Peak circular-only third coefficient | Median third coefficient scatter |
|---|---:|---:|
| Robust full | 0.061 | 0.121 |
| Natural full | 0.139 | 0.083 |
| Natural additional | 0.102 | 0.083 |

All entries are in km/s. Circular rotation alone produces a measurable third harmonic in this estimator. Subtracting the known circular leakage separately for each input is a simulation diagnostic unavailable to an observer. For the primary scores we kept it in both the mock spectra and predicted templates.

[Log](analysis.log) · [Classification with missing gas responses](../ddo133_response_holdout_1754066/README.md) · [Trial arrays](trials.npz)

Each reference array has axes response (circular control then four pairs), model (QUMOND, NFW, DC14), ring and fitted coefficient. Trial arrays exclude the control and add 144 paired noise placements between model and ring. The coefficient order is constant followed by cosine and sine for orders 1, 3 and 5. No target rotation measurements enter.
