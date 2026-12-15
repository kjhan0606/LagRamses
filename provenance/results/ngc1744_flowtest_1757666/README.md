# Can bisymmetric gas motion mimic the projected third harmonic in NGC 1744?

Grammar 1757666 ran [the projection test](../../tools/ngc1744_flowtest.py) at 64a66bb6 on the [same six full rings](../ngc1744_harmonics_1757653/README.md). The run checks all 432 sets of C1, C3 and S3 against that archive to absolute tolerance 1e-10 km/s. The 24 stellar configurations share one galaxy and H I map. We compare only matching stellar configurations. No measured speeds enter.

## Kinematic construction

At disc azimuth θ take the additional tangential speed to be a cos(2θ) + b sin(2θ) and the radial speed to be −a sin(2θ) + b cos(2θ). The projected speed perturbation is exactly sin(i) times a cos(3θ) + b sin(3θ), with the inclination factor multiplying both terms. The in-plane perturbation magnitude is sqrt(a²+b²). Interpolate a and b linearly in radius between the ring centres and continue their endpoint values beyond the interval. Apply the same H I weighting and differential beam to each perturbation before estimating harmonics. Beam mixing can leak power into C1.

First rescale the control's C1, C3 and S3 in each ring by the exponential of the fitted linear trend of ln(C1_Q/C1_control) versus radius. Then fit the additive beam-projected perturbation to the remaining twelve third-harmonic coefficients. This order tests sensitivity to a smooth calibration of the projected control. It does not rescale the gravitational field. Fit constant, affine and unrestricted radial coefficients. The first two also predict each omitted ring from the other five, conditional on the six-ring C1 calibration. Adjacent rings can share emitters. The unrestricted construction has twelve parameters for twelve targets and serves only to measure the amplitude needed for exact mimicry.

## Results

Medians across stellar configurations in km/s. Gaps and leakage are LOS RMS over the six rings and uniform azimuth. Peaks are the largest in-plane perturbation speed in each fit.

| Quantity | QUMOND versus NFW | QUMOND versus empirical RAR |
|---|---:|---:|
| Direct third harmonic gap | 0.792 | 0.331 |
| After differential beam and tracer weighting | 0.675 | 0.290 |
| After smooth rescaling | 0.660 | 0.331 |
| Constant flow, omitted rings | 0.702 | 0.318 |
| Linear flow, omitted rings | 0.304 | 0.131 |
| Linear flow, fitted rings | 0.189 | 0.081 |
| Linear flow peak | 1.993 | 0.983 |
| Linear flow leakage to C1 | 0.010 | 0.004 |
| Unrestricted peak | 3.050 | 1.274 |
| Unrestricted leakage to C1 | 0.036 | 0.015 |

The transfer matrix has condition number 16.41. Every unrestricted third-harmonic residual is below 2e-15 km/s. The direct gap exceeds the transferred gap across the tested maps. The linear flow reduces the omitted-ring gap even relative to the smallest rescaled gap across configurations. A constant flow has little predictive value here.

The construction permits a specially phased velocity perturbation without enforcing continuity or the Euler equations. It does not establish that the observed disc or a simulated halo produces it. Predictions from an evolved gas disc should test whether the required amplitudes, phases and radial variation arise consistently with the H I distribution. Until then, treat the third harmonic as a joint gravity and gas-motion diagnostic. The nominal static halo is only one control.

[Per-map table](products/gaps.csv) · [Velocity coefficients](products/flows.csv) · [Ranges](summary.txt)
