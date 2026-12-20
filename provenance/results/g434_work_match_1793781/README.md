# Group 434 at the same expansion factor

[Grammar 1793781](result.json) reached a = 0.015019007540725214
(z = 65.58) in 62 ΛCDM steps. The [QUMOND reference](epoch.json)
reached a = 0.015019007540725183 in 195 steps. The reference file
records an earlier rejection of ΛCDM job 1767882. Its restriction
still applies to that earlier calculation. We used the new ΛCDM
trajectory from z = 99 with minmod, CFL 0.1 and pressure correction
off. The previous run with CFL 0.2 reported 71 nonpositive cell
visits. We found none at the monitored stages this time. All
76,323,542 ΛCDM gas leaves had positive internal energy in the
saved state. The smallest value was 1.489 × 10⁻¹² in code units.

The source settings include gas cooling, heating, metal enrichment,
star formation and stellar and AGN feedback. Radiation transport
and dust are disabled. There are no stars or black holes here.
The snapshot contains 75,559,226 CDM particles in the volume.
Their number does not measure the resolution of a bound galaxy.
We use this epoch for a test of early gas dynamics. No result here
measures a rotation curve. The [short runs](../g434_heat_1792788/)
show a strong time step dependence of the integrated cooling.

## Quantities in the initial refinement region

[Job 1793789](../g434_work_pair_1793789/thermal.json) measured gas in
the same 15,116 level-8 cells of the two calculations. The region
is fixed in comoving coordinates. The speed dispersion is the
three-dimensional mass-weighted rms after subtracting the bulk
velocity in each model.

| Quantity | ΛCDM | QUMOND |
|---|---:|---:|
| Gas mass (10¹¹ solar masses) | 2.868 | 2.833 |
| rms peculiar speed (km/s) | 15.35 | 3.49 |
| Speed dispersion (km/s) | 12.20 | 2.35 |
| rms sound speed (km/s) | 0.970 | 0.959 |

The region samples an initial gas deficit in the baryon-only
realization. ΛCDM and QUMOND have different initial density and
velocity transfer functions, expansion histories and numerical
settings. Matching the expansion factor does not match elapsed age.

## Fixed mass maps

[Job 1793790](../g434_resolve_1793790/fields.json) solved for the
three-dimensional peculiar accelerations in a periodic volume.
The 256³ calculation averages the resulting vector field within
each complete octet in the mask. The 128³ calculation first averages
the input densities, then solves on that grid. The comparison
uses 1,625 cells of physical width 4.35 kpc. The last column
gives the rms of the vector difference between grids divided by
the rms on the finer grid.

| Mass map and gravity | rms on 256³ (10⁻¹² m/s²) | rms after mean subtraction | Grid difference |
|---|---:|---:|---:|
| ΛCDM gas and CDM, Newtonian | 15.523 | 12.067 | 4.16% |
| ΛCDM gas alone, Newtonian | 2.003 | 1.556 | 4.58% |
| ΛCDM gas alone, QUMOND | 14.097 | 11.685 | 5.10% |
| QUMOND gas, Newtonian | 0.218 | 0.143 | 0.43% |
| QUMOND gas, QUMOND | 5.227 | 3.398 | 0.68% |

The QUMOND rms is close to the ΛCDM value when we use the ΛCDM gas
distribution. Evolving the baryon-only initial conditions gives
a much smaller rms. Neither ratio tests agreement in direction.
Both calculations above are periodic reconstructions. They do
not measure convergence of the AMR force at a galactic radius.

The compact manifest covers the small files here. The original
manifests also refer to the unchanged data and logs on Grammar.
