# Group 434 fresh black hole mass at the density boundary

Grammar 1754866 ran [the conditional calculation](../../tools/g434_seed_bounds.py)
at a27b25c. The source hash matches the sink routine in build 1752438.
The [twelve-step deck](../lcdm_g434_twelve_1753530/effective.nml) supplies the
cosmology and n_star = 1 H/cm³. That run has sinks disabled. Here we
evaluate hypothetical cells with star formation and fresh seeding enabled,
Mseed = 100000 and no mass_sink_seed override. The implementation uses
2e33 g per input mass unit, so the cap is 100580 solar masses using
1.98847e33 g per solar mass. The input manifest refers to the staged job.

In kjhan_make_sink the active threshold is the Jeans density J, with
four cell widths per Jeans length. The user n_sink test is commented out.
Both gas and deposited stellar densities must reach n_star, expressed in
the same units. For a cell with mass B per unit hydrogen number density,
the gas floor is max(n_star, J) and the seed receives min(cap, B(n − J/4)).
The full cap requires n ≥ max(n_star, J, cap/B + J/4). We varied the
effective square root of pressure over density after the code floor.
The stellar mass equivalent in the table is a deposited density times
volume. Particle deposition weights prevent its interpretation as a count.

At z = 0 and 3 km/s, the following cells sit exactly at the gas floor.

| Level | Width (pc) | Gas floor (H/cm³) | Mass (solar) | Gas density for cap (H/cm³) |
|---|---:|---:|---:|---:|
| 17 | 283.2 | 1 | 100580 | 1 |
| 18 | 141.6 | 1 | 76605 | 1.26 |
| 19 | 70.8 | 2.54 | 21713 | 9.47 |
| 20 | 35.4 | 10.17 | 10856 | 73.22 |
| 21 | 17.7 | 40.69 | 5428 | 575.58 |

The [45 rows](bounds.csv) span a = 0.25, 0.5 and 1. Equal proper cell
widths give equal thresholds in this model. Some candidate levels are
unavailable at early epochs due to refinement holdback. The test assumes
a marked, eligible leaf with sufficient stars and no competing sinks.
Changing the pressure changes the result. At L20 and 10 km/s the first
eligible gas density already supplies the cap. No seed frequency follows.

For the resolution comparison record the parent cell width, pressure,
Jeans density, deposited stellar density and actual gas debit at every
new seed. Check the seed mass distribution before attributing any
change in the inner rotation curve to the gravity model.
