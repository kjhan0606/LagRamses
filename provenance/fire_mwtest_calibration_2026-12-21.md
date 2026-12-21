# A small error in the velocity scale can change the model choice

We tested the [absolute score](fire_mwtest_shape_2026-12-21.md) over
an interval of common velocity errors. At each azimuth we required
the score to recover both circular controls **for every factor in the
interval**. In the main case with angles estimated from the light, 13 of
24 views passed at zero error. Only three passed throughout ±2%.
The same test with known geometry fell from 21 to five. These counts
measure robustness to a systematic shift. They are not the predicted
frequency of errors for an observing programme.

| Allowed velocity error | Both controls, inferred | Both plus gas, inferred | Both controls, known | Both plus gas, known |
|---|---:|---:|---:|---:|
| 0 | 13 | 10 | 21 | 14 |
| ±0.5% | 13 | 9 | 17 | 8 |
| ±1% | 10 | 4 | 13 | 6 |
| ±2% | 3 | 2 | 5 | 3 |
| ±3% | 2 | 1 | 5 | 3 |
| ±5% | 2 | 1 | 5 | 3 |
| ±10% | 2 | 1 | 4 | 3 |

Each entry counts views out of 24 at inclination 60° and beam FWHM
1 kpc. The gas column additionally requires the simulated gas profile
to be closer to its parent ΛCDM prediction throughout the interval.
The gas need not follow circular orbits. All five paired successes
with known geometry at ±2% came from m12i. In m12f at that tolerance
the original circular control failed the robustness test in all eight
views, even though the gas favoured its parent model in every view.
The two tests address different aspects of recovery.

## Calculation

[Grammar 1800139](tools/rar_fire_mwcalibration.py) used the same
14 rings, thin templates and minimum score difference of 0.0001 dex.
For a given target and model write μ and σ for the mean and population
standard deviation of twice the log₁₀ speed ratio. A multiplicative
change f in the target speed shifts μ by x = 2 log₁₀ f. The root mean
square score then equals √((μ+x)²+σ²).

We evaluated the difference of scores at both limits, both possible
cusps and the stationary point when it lies inside the interval.
The code recovered the previous absolute scores at zero error and
checked the extrema against a direct scan of 501 shifts for each
target. Bisection gives the largest symmetric interval that passes,
capped at 10%. In the [individual tolerances](results/rar_fire_mwcalibration_1800139/tolerances.csv)
−1 indicates failure at zero and 0.1 indicates success up to the cap.
[Counts for all angles and beams](results/rar_fire_mwcalibration_1800139/counts.csv)
and [analysis choices](fire_mwtest_calibration_plan_2026-12-21.md)
are available separately.

This sensitivity test keeps the same sky pixels, masses, geometry
and halo. It cannot mimic a change of the physical inclination or
distance in a reconstructed mass map. The three simulated galaxies
and their repeated projections cannot establish a universal precision
requirement. They do show why a comparison based on absolute speeds
should propagate a shared calibration uncertainty across radii.
