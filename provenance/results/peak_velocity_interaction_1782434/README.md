# Gravity response and full model contrast at the first paired epoch

Grammar 1782434 measured peculiar velocities from pilot QUMOND (Q),
Newtonian baryons (N), and LCDM (L) in the same central L14 cube.
For each spatial difference operator D, the numerator is the RMS norm
of D(Q − N). The denominator is the RMS norm of D(Q − L). We subtract
vectors before taking norms. This ratio is neither a variance fraction
nor a causal decomposition. Only Q and N share the initial gas fields
and expansion history. The denominator includes the LCDM particle
realization, different transfers and numerical resolution effects.

| Cells | Q − N (m/s) | Q − L (m/s) | Ratio | Ratio after removing the mean gradient |
|---:|---:|---:|---:|---:|
| 1 | 0.04589 | 226.20 | 0.000203 | 0.00000544 |
| 4 | 0.18354 | 793.45 | 0.000231 | 0.00000627 |
| 16 | 0.73417 | 2439.72 | 0.000301 | 0.00000832 |

These overlapping segments at a = 0.01007596192292711 sample one early
zoom. They do not measure galaxy rotation. The implementation reproduces
the original increment, varying increment and second difference of the
paired response in 1782371. Analytic tests cover reversed, unchanged
and doubled responses. Adding a common constant velocity to the pilot
pair gives a null interaction. No exchanged simulation enters this table.

Grammar 1782436 waits for exchanged QUMOND 1782431, exchanged Newtonian
baryons 1782432 and calibrated LCDM 1782345. Its original controls are
1782177 and 1782256. For the same operators, the interaction is
D[(Q_swapped − N_swapped) − (Q_original − N_original)].
The signed projection onto the original response measures the component
parallel to it. Its norm also includes changes in direction. A response
to exchanging initial velocities at fixed density is a sensitivity test.
The exchanged fields do not describe a consistent primordial growing mode.
