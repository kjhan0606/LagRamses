# Gravity response to the reference amplitude

Grammar 1781041 ran two periodic Poisson solves for each baryon-only
density contrast, using a0 = 1.2e−10 m/s² and the lagRamses code length
convention. The gas velocities do not enter this instantaneous calculation.
The pilot rms values reproduce the archived native initial forces to
relative tolerance 1e−6. The largest discrete Poisson residual is
1.35e−12 relative to its source.

| z = 99, 256³ | Newtonian rms (m/s²) | QUMOND rms (m/s²) | Ratio |
|---|---:|---:|---:|
| Pilot | 1.48546e−12 | 1.36239e−11 | 9.17148 |
| [Reference](../peak_reference_ic_1781020/) | 1.51416e−12 | 1.37625e−11 | 9.08916 |

The density amplitude increased by 1.9322%. Newtonian acceleration
increased by the same fraction. QUMOND acceleration increased by
1.0172%. Multiplying the old QUMOND field by the density ratio gives
a 0.906% relative error. Using the square root of that ratio gives
0.0555%. A least-squares scalar fit leaves 0.00598% in relative norm.

These volume statistics compare two input amplitudes under fixed
boundary conditions. The Newtonian gas provides a gravity control.
There is no CDM component here. The uniform Python calculation does
not validate AMR boundaries, time evolution or a galactic RAR.
