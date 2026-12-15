# Momentum retention at fixed Jeans pressure

Grammar build 1751481 and step job 1751515 passed. The ordinary CPU
AMR solver used the same proper coefficient and two identical gas-only
decks at z = 49. Input, executable and output hashes passed in the
original directories. See step_1751515/output_policy.txt for the paths
and the zero-dump schedule. The proper branch reproduced the complete
parsed history of [1751376](../g434_jeans_1751336/step_1751376/summary.json).

At the initial epoch, both floors activated in 1,016 cells. The ledger
sums the loss of local momentum magnitudes with cell-volume weights.
All quantities below use code units.

| First update | Kinetic conversion | Thermal source |
|---|---:|---:|
| Scalar momentum loss | 1.0742980e-4 | 0 |
| Kinetic energy converted to heat | 6.4586024e-9 | 0 |
| Net energy supplied | 3.5388207e-7 | 3.6034067e-7 |

The extra energy supplied by the thermal variant equals the kinetic
energy converted by the original operation to roundoff. Each AMR
level passed the energy comparison separately. The thermal floor
preserved momentum at every logged call. Neither Mach limiter fired.
The first timesteps were 1.05519e13 and 1.00205e13 seconds, respectively.
Only the initial update has matched epochs.

The [boost and ring tests](../../rar_g434_hydro_slots.md) isolate the
frame dependence of the original operation. The thermal control keeps
the momentum but injects energy. The gas box does not test galaxy
rotation, the AGN Mach limiter in live feedback, or the QUMOND path.
The production solver has not been modified.
