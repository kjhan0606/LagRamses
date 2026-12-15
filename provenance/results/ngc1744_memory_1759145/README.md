# Rotation history and the third harmonic in NGC 1744

Grammar 1759145 at 78a78bd0 compared [the new halo histories](../ngc1744_inertial_1759139/README.md) with QUMOND at a common 60 Myr and baryonic pattern speed of 10 km s⁻¹ kpc⁻¹. The [comparison](../../tools/ngc1744_memory.py) checks the zero-contrast halo against the archived spherical solution and a separately recomputed half-step solution. Observed velocities stay withheld.

For the history comparison subtract the raw projected coefficients at the same halo orientation and contrast. For the comparison with QUMOND first match the intercept and slope of ln C1 by multiplying the halo coefficients by a smooth radial factor. The third-harmonic gap is the RMS over both harmonic components on six rings. Select the density winner using the smallest H I quadrupole RMS among the 24 nonzero contrasts and orientations plus the sphere. Separately report the nearest nonspherical velocity template as an exploratory lower envelope of this finite grid.

| Shell contrast | Median change of third coefficients (km/s) | Range (km/s) | Largest change in this difference on halving the time step (km/s) |
|---|---:|---:|---:|
| 0.10 | 0.1992 | 0.1969–0.2012 | 0.00000104 |
| 0.20 | 0.3981 | 0.3928–0.4036 | 0.00000211 |
| 0.30 | 0.5959 | 0.5878–0.6071 | 0.00000324 |

For each amplitude the 32 entries are eight angles and four stellar reconstructions of the same galaxy. These are ranges within this grid. The small time-step dependence does not address spatial resolution, boundary conditions, imposed damping or the validity of the forcing history.

At 96 steps per 10 Myr the spherical QUMOND to halo gap is 1.148–1.569 km/s. After selecting on H I density alone it is 0.682–0.894 for stationary halos and 0.624–0.648 for corotating halos. Each selection reaches the largest tested contrast of 0.30. The preferred endpoints are 0° and 22.5°, respectively. Thus one should test how much a change of orientation can absorb the history effect before inferring halo rotation from these differences. The grid does not measure the population frequency of such halos. These tests involve one-way tracer dynamics at an imposed age.

[Selected cases](products/summary.csv) · [All scores](products/scores.csv) · [History and time-step changes](products/history.csv) · [QUMOND](products/qumond.csv)
