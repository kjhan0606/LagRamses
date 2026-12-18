# Halving the QUMOND parent time step

Grammar 1776009 ran 1242 steps on the same periodic 256³ grid with
the same initial gas field and minmod reconstruction as the
[621-step run](../peak_parent_qepoch_minmod_1774530/). Both reached
a = 0.02000715729523 from z = 99. Neither formed stars or sinks.

| Quantity | 621 steps | 1242 steps |
|---|---:|---:|
| Time step in code units | 0.0425 | 0.02125 |
| Gas density contrast rms | 0.005765305 | 0.005765315 |
| Acceleration rms in code units | 6.799438e-6 | 6.799445e-6 |
| Mass-weighted rms speed (km/s) | 31.65102 | 31.65100 |
| Rms sound speed (km/s) | 0.72723 | 0.72711 |
| QUMOND / Newtonian rms acceleration for the same final gas | 7.154114 | 7.154108 |

The [energy inventory](../peak_parent_energy_1776016/) gives a positive
minimum specific thermal energy of 0.14119 km²/s². Its total gas energy
matches the recorded value within 1e-13 fractionally. The logged econs
includes gravitational work. This check cannot establish conservation
of the combined gas and gravitational energy.

An [independent solve](../peak_epoch_tidal_1776017/) on the final gas
reproduces the logged rms force to within 4e-15 fractionally. The
Newtonian denominator uses the same evolved QUMOND source without CDM.
The ratio is neither a comparison with LCDM nor a rotation speed.
Each cell spans 11.58 physical kpc. See [gas motions](../peak_gas_motion_1776605/).
The original manifest grammar.sha256 covers the snapshot and rank logs
on Grammar. The local manifest covers the selected records.
