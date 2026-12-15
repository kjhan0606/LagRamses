# NGC 1744 predictions conditional on the H I quadrupole

Grammar 1757769 at 2d1d085a uses the [18 gas tracks](../ngc1744_pattern_1757722/README.md). The [analysis](../../tools/ngc1744_histories.py) replays both density errors and both velocity projections at all 90 grid, speed and time combinations. The input contains modeled velocities only. Neither the age nor pattern speed is independently measured here.

## Selection and sensitivity

On each gravity grid choose the pattern speed and age separately for QUMOND and the Newtonian baryon plus NFW control. Minimize the mean squared complex error in the H I quadrupole over six rings. The 27 choices per law span 10 to 90 Myr in 10 Myr steps at pattern speeds 0, 10 and 20 km/s/kpc. The unforced initial condition serves as a reference. After selecting the histories match the control's C1 to QUMOND by fitting a log ratio linear in radius. Apply the multiplicative correction to C1, C3 and S3.

For each omitted ring repeat both the morphology selection and the velocity trend fit on the remaining five. Report the pooled RMS across the six omitted predictions. The velocity gap is the RMS of the difference of two model signals averaged over ring and azimuth. The density error uses both components of the normalized quadrupole with no azimuthal RMS factor. Adjacent rings share beam support and the complete gas map entered the gravitational source. The omissions diagnose sensitivity within one galaxy.

Separately, enumerate every pair within each tolerance on the six-ring density RMS relative to the best value for its own model. The 5, 10 and 25 percent allowances are sensitivity choices without a confidence interpretation. The improved set requires strictly smaller error than initialization for each law. The smallest third harmonic gap identifies a possible degeneracy within a set. It does not select the primary history. The live prediction weights velocities by the simulated tracer, while fixed uses the measured gas light.

## Results through 90 Myr

All three grids select speed 10 for both laws, 60 Myr for QUMOND and the last available epoch of 90 Myr for NFW. This endpoint requires an extended run. NFW keeps that same solution for all 18 omissions. QUMOND changes to 70 Myr on the base and wide grids when omitting 120 arcsec, and to speed 20 on the fine and wide grids when omitting 200 arcsec.

| Grid | Live third | Omitted third | Omitted C1 shape | Minimum third within 10% | Minimum third within 25% |
|---|---:|---:|---:|---:|---:|
| Base | 1.020 | 1.001 | 0.298 | 0.854 | 0.756 |
| Fine | 1.040 | 1.001 | 0.270 | 0.869 | 0.683 |
| Wide | 1.022 | 0.961 | 0.302 | 0.851 | 0.667 |

All gaps in km/s. Merely requiring improvement over the initial state permits 10 Myr QUMOND and 30 Myr NFW at speed 10 with gaps of 0.045 to 0.048 km/s. Pooled omitted density errors favor different laws across grids. No observational preference follows.

[Selections](products/selected.csv) · [Sensitivity](products/bounds.csv) · [Predictions](products/predictions.csv)
