# NGC 1744 density selection through 180 Myr

The [initial comparison](../ngc1744_histories_1757769/README.md) selected NFW at the last sampled time of 90 Myr. Grammar 1757797 at a893d377 doubles the duration of all 18 [tracer histories](../ngc1744_pattern_1757722/README.md). The [batch](../../tools/ngc1744_extended.sbatch) requires byte-identical conservation, ring and summary tables through 90 Myr. All other model settings stay fixed. Each gravity grid has 54 choices per law. Only modeled velocities enter.

The [selection rule](../../tools/ngc1744_histories.py) independently minimizes each model's H I quadrupole error. Fit a log-linear C1 normalization and slope in radius to compare the two velocity predictions. Omission tests remove one ring from both selection and trend fitting. The RMS over omitted predictions measures sensitivity to the radial sampling. It cannot test predictions for a new galaxy. The tolerance ranges use the relative increase in density RMS over each law's optimum and carry no assigned probabilities.

## Results

All grids select pattern speed 10 km/s/kpc for both models, at 60 Myr for QUMOND and 110 Myr for NFW. Both times now lie inside the tested interval. They describe elapsed forcing in the idealized annulus, not inferred galaxy ages. Across omissions the QUMOND choices span 60 to 70 Myr, sometimes at speed 20, and the NFW choices span 100 to 120 Myr at speed 10.

| Grid | Selected third | Omitted third | Omitted C1 shape | Minimum third within 10% | Minimum third within 25% |
|---|---:|---:|---:|---:|---:|
| Base | 1.021 | 1.021 | 0.265 | 0.854 | 0.775 |
| Fine | 1.040 | 1.036 | 0.238 | 0.869 | 0.683 |
| Wide | 1.023 | 0.987 | 0.269 | 0.851 | 0.667 |

All values in km/s use evolved tracer weights. Pooled third gaps with fixed observed H I weights are 1.007, 1.032 and 0.983 km/s respectively. The pooled omitted density errors on the wide grid are nearly equal (0.07664 and 0.07681). These are dimensionless complex quadrupole errors.

With only improvement over initialization required, QUMOND at 10 Myr and NFW at 30 Myr, both at speed 10, can approach within 0.045 to 0.048 km/s. The narrow selections retain more separation, but choosing a tolerance to maximize that separation would bias the result. A physical data comparison needs an independent estimate of morphology uncertainty including the H I reduction and incomplete dynamical model. These runs represent one stellar reconstruction and an imposed field with fixed damping. The nominal halo supplies no live cosmological response.

[Selections](products/selected.csv) · [All tolerances](products/bounds.csv) · [Signed predictions](products/predictions.csv) · [Evolution](products/summary.csv) · [Conservation](products/checks.csv)
