# A velocity discrepancy in the initial conditions for Group 451

The [paired wavelength test](../g451_wave_pair_1890940/) found a
discrepancy in the weak velocity modes of the original zoom. Grammar
1891042 compared the periodic base grid to a uniform grid using the
same original transfer table at redshift 99. Both arrays have $256^3$
cells. A direct Fourier sum predicts the velocity using the stored
white noise and the signed velocity transfer before any gas evolution.

## Registration

The uniform run read cached noise from Group 434. The original cache
includes a displacement of $(-50,119,10)$ base cells even though the
uniform run applies no additional shift. Job 1891024 used the absolute
Group 451 shift and stopped at the noise check. Job 1891042 used the
relative translation $(-60,-21,46)$ from the cache to Group 451.
All 16,777,216 samples matched exactly. We translated all four uniform
fields by the same amount. No phase, amplitude or offset came from a
fit to the gas.

## Velocity in the two bands

Let $n=kL/(2\pi)$ and $L=25$ comoving Mpc/h. Entries are rms vector
speeds in km/s. Differences use complex coefficients before taking
the norm. Each band includes both signs of the wavevector.

| Velocity field | $0<n\le8$ | $8<n\le32$ |
| --- | ---: | ---: |
| Prediction | 0.140395 | 6.63870e-7 |
| Uniform minus prediction | 4.10158e-11 | 3.28050e-10 |
| Zoom base minus prediction | 6.45081e-5 | 2.59698e-5 |
| Longitudinal part of zoom discrepancy | 6.31858e-5 | 2.41573e-5 |
| Transverse part of zoom discrepancy | 1.29940e-5 | 9.53168e-6 |

The relative difference for the zoom is 0.0459 per cent in the long
waves. In the shorter band the zoom discrepancy reaches 39.1 times
the prediction whereas the uniform discrepancy reaches only 0.0494
per cent. The longitudinal component dominates the difference in the
shorter band. A scalar transfer alone cannot supply the transverse
component. The absolute discrepancy remains below 0.03 m/s in the
shorter band.

## Spatial check and interpretation

We split the real-space zoom minus uniform velocity into the 8,957
marked base cells, 19,232 other cells within four grid steps along
each axis of a marked cell, and the other 16,749,027 cells. We
transformed each piece and projected the result onto the full
difference in the same band. The projections divided by the squared
norm sum to unity. They can be negative and are not power fractions.
In the shorter band the projections are −0.000235, 0.02845 and
0.97178. The residual extends beyond the marked cells. The last
region occupies almost the whole box. The projections cannot locate
the source of the discrepancy.

The full periodic base array includes covered cells. The comparison
neither measures velocities on the composite mesh of active leaves
nor establishes a bias in collapse time. The discrepancy already
appears before lagRamses advances the gas. Do not use the original
zoom and a single Fourier-filtered field as a clean pair. For a
physical test, compare two fields constructed with a common numerical
operator. Check the velocity divergence on active cells and repeat
the comparison after initialization before attributing the growth of
short waves to gravity.

[Measurements](location.json) include the density checks and mean
squares in each spatial region. The [analysis](../../tools/g451_velocity_box.py)
uses the previous job's component norms as an independent check.
The job completed in 26 seconds. No simulation files changed.
