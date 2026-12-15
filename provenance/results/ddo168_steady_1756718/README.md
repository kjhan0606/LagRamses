# DDO 168 with a steady twofold flow

Grammar job 1756718 completed in 16 s. The QUMOND middle-ring error is
smaller than the prescribed baryons plus NFW error in 28 of 32 matched
settings at 69 degrees, previously 32 of 32. At 57 and 63 degrees it
remains larger in all 32 settings. Both 256 and 512 grids give these
counts. Settings reuse one galaxy and carry no independent statistical
weight.

## Results for the 512 grid

| Inclination | Middle joint error | Model separation | Peak radial flow | Endpoint error |
|---|---:|---:|---:|---:|
| 57° | 5.70–6.83 | 0.181–0.318 | 7.07–13.42 | 0.97–2.66 |
| 63° | 3.35–5.03 | 0.038–0.177 | 8.92–36.83 | 3.27–4.08 |
| 69° | 2.07–6.39 | 0.038–0.172 | 20.45–53.51 | 3.11–3.86 |

Ranges in km/s include both models. The middle errors exceed the separation
of the paired predictions throughout. At 69 degrees the model requires large
in-plane radial velocities even at the low end of the range. These are
fitted amplitudes, with no independent detection. The residual endpoint
errors show that imposing steady continuity also limits the training fit.

The [photometric axes](../ddo168_shape_1756707/README.md) do not justify
fixing the high inclination at the adopted kinematic position angle.
A joint orientation test with independent constraints on flow amplitudes
is needed before interpreting any ranking.

## Assumptions and checks

We restrict the [earlier affine harmonic test](../ddo168_bridge_1756645/README.md)
by imposing source-free steady continuity on a thin axisymmetric tracer.
For each phase alpha = 0 or pi/2, radial and tangential perturbations are
U sin(2 theta - alpha) and V cos(2 theta - alpha). Continuity gives

    2 V = (1 + d ln Sigma / d ln R) U + R dU/dR.

Each U is affine in R. The density slope uses the same smoothed annular
intensity estimator, support and bandwidth as the pressure calculation.
The two phases allow arbitrary orientation. The velocity projection checks
the first and third harmonic identity against the trigonometric expression.
The observed intensity and mask weight the beam operator as before.

Six parameters include four radial flow coefficients and a separate affine
circular correction. Equal-weight least squares fits the eight endpoint
coefficients. End_norm is the norm of the remaining endpoint errors.
Joint is the four-component middle-ring error norm. Peak_U and peak_V
give separate maxima of in-plane quadrature amplitudes over sampled radii
between the two endpoints. Other velocities are line-of-sight km/s.

This model enforces continuity for an azimuthal average, with a numerically
interpolated slope. It does not solve momentum balance or constrain the
outer boundary. The middle velocity coefficients never enter the endpoint
fit, but pressure, masking and intensity use the full maps. The script
reproduces the preceding harmonic, score and affine prediction tables
byte for byte.

[Flow fits](products/flows.csv) · [Ranges](summary.txt)
