# How much do two extra radii help in IC 1954?

The outer extension failed the [imaging rule](../ic1954_blind_inputs/extension.md).
No opposing pair at 136 arcsec met all geometry and coverage conditions.
Five pairs survived at 120 arcsec, below the required seven. The original
40, 72 and 104 arcsec and the exploratory 40, 56, 72, 88 and 104 arcsec
samples share nine opposing pairs. We added the latter test after inspecting
coverage. These are static force predictions from one galaxy. We opened
no observed velocities, uncertainties or spectral cubes.

Grammar [1775038](../ic1954_blind_1775038) repeated the 20 mass and mesh
cases. The original predictions, angular matches and metadata agree byte
for byte with 1765710. The radial table includes model values on uncovered
rays for auditing. Only the supported common directions enter this forecast.
Job 1775061 checked 400 three-radius predictions and compared QUMOND with
NFW and DC14. Each source pair uses one halo at all radii. We searched
a 21 by 21 grid of halo parameters and refined eight source pairs per
scenario. We removed a free constant and slope in speed from each difference.
See the [statistical assumptions](../ic1954_blind_inputs/interior_diagnostic.md).

## Feasible close pairs

The table allows the centre, orientation and CO factor to vary between
models. The first two power columns assume independent Gaussian errors of
1 km/s per radius. Power refers to an ideal one-sided 5% test with a known
pair and direction. Each feasible pair gives an upper bound on worst-case
power. It does not estimate the probability of identifying the true model
in IC 1954.

| Halo | Three radii | Five radii | Five-radius error needed for 90% power |
|---|---:|---:|---:|
| NFW | 8.3% | 38.5% | ≤0.462 km/s |
| DC14 | 5.0% | 22.7% | ≤0.306 km/s |

For the DC14 pair that matched at three radii, the residual norm rises
from effectively zero to 2.404 km/s at five. A new feasible pair brings
the five-radius norm down to 0.896 km/s. A positive sampled minimum does
not rule out closer matches. At adjacent correlation 0.5 the five-radius
power bounds are 49.4% for NFW and 27.7% for DC14. Even fixing the same
nominal baryons and geometry across models gives only 50.9% and 28.8%
for the close pairs at independent 1 km/s errors.

[Job 1775089](../ic1954_sampling_check_1775089) reproduced all 32 distances
by propagating the full covariance of second differences. With independent
errors at five radii and nominal CO, the sum of shifts of the two profiles
under mesh refinement reached 0.453 km/s across the discrete halo grid.
Each matched comparison had a positive margin after subtracting its own
shift. This check does not cover all source pairs or bound continuum error.

The extra samples help constrain the shape but do not justify opening
velocities for a decisive single-galaxy test. The precision thresholds
are necessary conditions in the stated model. The observations would also
require beam and pressure modelling, noncircular motion and a calibrated
uncertainty model. The conditional halos are not cosmological simulations.
