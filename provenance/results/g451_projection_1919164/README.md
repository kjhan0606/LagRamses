# G451 rotation speeds at a common baryonic acceleration

A difference in the distribution of emitting gas can mimic a difference in the radial acceleration relation. We tested whether the [rotation estimator](../../tools/g451_sky_rotation.py) evaluates velocity at the radius used for the force, and how beam smearing changes the comparison. All numbers below come from [synthetic thin discs](../../tools/test_g451_projection_chain.py). They do not measure an effect of gravity in G451.

## A null test and an injected signal

We chose force radii of 1, 2 and 4 proper kpc. Each annulus contains 64 emitting points at 0.75 times its nominal radius and another 64 at 1.25 times that radius. The inner and outer rings carry relative weights of 9 to 1 in the first disc and 1 to 9 in the second. Both discs rotate at 40 km/s per kpc in the null test. They also have radial and vertical velocities that vary linearly with radius. The test injects these values after the AMR reader. We independently supply the same decreasing baryonic acceleration profile to both discs, with three source grids spanning ±1 per cent. This isolates the velocity measurement from the gravity solver.

At 1 kpc the mean emission radii are 0.8 and 1.2 kpc. Fitting a single velocity across each annulus gives 32 and 48 km/s. Assigning both velocities to 1 kpc would produce an apparent difference of 2 log₁₀(48/32) = 0.35218 dex. The new fit allows the constant, cosine and sine terms to vary linearly with radius. Both estimates then give 40 km/s at 1 kpc. This result holds for the linear velocity field used here. Curvature, finite thickness and an uncertain disc orientation can each affect the estimate in a galaxy.

| Ratio of the second speed to the first | Input difference in log acceleration | Annular fit | Fit at the force radius |
| --- | ---: | ---: | ---: |
| 1.00 | 0.00000 | 0.35218 | 0.00000 |
| 1.12 | 0.09844 | 0.45062 | 0.09844 |

The [comparison](response.json) uses eight position angles at each inclination of 45°, 60° and 75°. Removing emission inside the central force radius of 2 kpc in the second annulus of one disc leaves no adjacent pair of supported radii. The comparison then reports no common projection and the continuation test does not stop the integration.

## Separating beam smearing from viewing geometry

For the same two discs with identical rotation curves, we tested one position angle at inclination 60°. The pixels subtend 0.0625 proper kpc. The table gives the range of the apparent contrast in dex over the six samples at fixed baryonic acceleration. These samples lie on two radial intervals and are correlated.

| Gaussian FWHM in kpc | Change due to the Gaussian alone | Total change from direct projection |
| --- | ---: | ---: |
| 0 | 0 | +0.00045 to +0.00524 |
| 0.5 | −0.01309 to +0.09815 | −0.01126 to +0.10339 |
| 1.0 | +0.02391 to +0.12456 | +0.02574 to +0.12980 |

The [analysis](../../tools/g451_equal_acceleration.py) compares position angles that are usable in the direct projection, the unsmoothed image and the smoothed image. It matches angles separately within each disc, then differences the medians of log acceleration between discs. It records the changes due to pixelization and Gaussian smoothing on this common set. The remaining change measures the effect of allowing the set of accepted sightlines to vary. If an inclination lacks shared angles, the analysis reports that limitation. The example illustrates why one must measure these effects for each galaxy before interpreting an apparent offset. Its values are specific to the adopted emission weights.

## Use in the zoom simulations

The [new plan](replacement.psv) follows the original level-13 writers 1915476 and 1915477. We checked [scheduler acceptance](cac.json), [spooled scripts](scripts.psv), [job records](verified.json) and the [projection script](projected-check.json). We left the level-12 schedule and both pairs of initial integrations in place. No new hydrodynamic integration or snapshot was requested by this change.

The [epoch selection](../../tools/g451_first_rar.py) and [continuation test](../../tools/g451_l13_history.py) now use the same condition. Both discs must have a supported projected interval below the reference acceleration where the baryonic acceleration decreases outwards. This condition tests coverage in the direct level-13 projection. It cannot establish numerical convergence or observational detectability. The [resolution comparison](../../tools/g451_ic_resolution.py) checks that the selected stellar centres in each cosmology are unique mutual nearest neighbours with overlapping tracer apertures across resolutions. If this check fails, the analysis preserves the profiles and withholds the comparison. Further evolution then requires a separate decision. Spatial matching alone cannot establish common ancestry.

The [124 tests](tests.log) include the synthetic cases above. A separate [38-test run](isolated.log) used only the Python modules copied by the projection job. The two command-line comparisons reproduced all four changes at 18 synthetic samples. To reproduce the synthetic results from [this revision](revision.txt), run the following from the repository root.

```sh
cd provenance/tools
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -sB test_g451_projection_chain.py
```
