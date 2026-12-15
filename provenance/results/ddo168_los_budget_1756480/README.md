# How large a velocity bias would remove the DDO 168 bend residual?

Grammar 1756480 at 7bbc6f1b remeasures each of the 192 [matched pairs](../ddo168_projected_1756468/README.md) and holds the geometry, mask, pressure and templates fixed. The correction is applied to the magnitude of the projected first cosine coefficient at each ring. After division by sin(i), the changed rotation speed is squared, pressure is restored, and the three-ring bend is recomputed. Roots are checked to 1e-10 dex.

For the observed positive excess, increasing both endpoint speeds and decreasing the middle speed maximally lowers the bend under a common bound on the absolute shift per ring. This follows from the signs of the interpolation weights and monotonicity on the positive-speed branch. The all columns give the smallest such bound, and middle changes only the middle coefficient. Both are in km/s. Neither is the effect of a uniform systemic velocity offset.

| Inclination | QUMOND minus halo bend (dex) | All rings, either model (km/s) | Middle only (km/s) |
| --- | --- | --- | --- |
| 57° | −0.00552 to −0.00125 | 2.29–2.81 | 4.67–5.82 |
| 63° | −0.00089 to +0.00345 | 1.67–2.13 | 3.44–4.47 |
| 69° | +0.00383 to +0.00864 | 0.85–1.74 | 1.71–3.67 |

At 63 degrees the norm of the remaining fitted middle-ring harmonic coefficients is 5.84–6.09 km/s. This norm is neither the uncertainty nor the bias of the first cosine coefficient. We have not established the required pattern of shifts. A model of streaming, geometry and measurement covariance is needed to assess its plausibility. The sign reversal of the model difference with inclination and the shared observational residual limit interpretation on this development galaxy.

[Summary](products/summary.csv) · [Paired calculations](products/cases.csv)
