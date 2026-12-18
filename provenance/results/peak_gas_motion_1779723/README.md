# Relative gas velocities and heat in the periodic parents near z = 49

Grammar 1779723 compared all 256³ cells at a = 0.020007157295234.
The code now lives in peak_oct_energy.py and matches the executed
Python source at 61023ffc byte for byte. The separate gas rotation
analysis remains in peak_gas_motion.py.

For each native group of eight cells we subtract its mass-weighted
mean peculiar velocity. We check the kinetic energy split separately
in every group and recover the stored gas mass and total gas energy.
The group side is 23.16 proper kpc in the snapshot units. The table
gives three-dimensional mass-weighted speeds in km/s and specific
internal energy in (km/s)². The last column gives the fraction of gas
mass in groups where the relative RMS exceeds the RMS sound speed.

| Model | Steps | RMS speed | Relative RMS | RMS sound speed | Specific heat energy | Mass fraction |
|---|---:|---:|---:|---:|---:|---:|
| Newtonian baryons | 621 | 2.854 | 0.0490 | 0.7271 | 0.47579 | 0 |
| QUMOND | 621 | 31.651 | 0.5756 | 0.7272 | 0.47598 | 0.14079 |
| QUMOND | 1242 | 31.651 | 0.5756 | 0.7271 | 0.47582 | 0.14087 |
| LCDM | 7 | 71.999 | 6.691 | 1.821 | 2.98369 | 0.99976 |
| LCDM | 28 | 72.485 | 6.732 | 1.684 | 2.55196 | 0.99999 |

For the matched 621-step gas-only pair, QUMOND increases the specific
energy from 4.549 to 501.369. The mean motion of the groups accounts
for 500.728 versus 4.072. The thermal difference is below 0.0002.
This decomposition applies to the saved endpoint, not to the earlier
[80-step log comparison](../peak_force_history_1779703/).

At the shorter time steps LCDM has about 11.7 times the QUMOND relative
RMS speed. The LCDM thermal term falls by about 14.5% as the step cap
decreases. Its precision is unresolved. The two models use different
initial spectra and expansion histories. Relative velocities include
shear and infall. This statistic cannot identify shocks, turbulent
support or disc rotation. Fixed mesh spacing and alignment remain
limitations. The mass fractions do not measure the incidence of shocks.
