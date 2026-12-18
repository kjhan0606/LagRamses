# The nested density and velocity windows at the l_PP zoom centre

Grammar 1775764 applied the [transfer windows](../peak_mass_transfer_1775751/)
to the actual L12 and L13 baryon inputs at z = 99. We used the registered
centre in both models. Every cell intersecting the larger sphere must be
inside the common refinement mask. We integrate a piecewise constant
field. Each transverse cell uses 4 × 4 or 8 × 8 midpoint samples,
with exact vertical lengths inside the sphere at each sample.
Each sphere has unit total weight. The recorded volume discrepancy
precedes this normalization.

Density is the mean baryon density contrast. Velocity is the norm of
the volume-averaged peculiar velocity in km/s. For the difference we
subtract the outer mean vector before taking the norm. All predictions
use the same initial baryonic mass, not an equal halo mass. Only
the analytic rms is shared across mesh levels. The two meshes are
nested in one realization, and the position was selected from the
parent catalogue. Values divided by rms are not detection significances.
Input hashes refer to the original Grammar directory.

## Mean density contrast inside R minus the mean inside 2R

| Initial baryon mass (solar masses) | L12 Q input | L13 Q input | L12 LCDM | L13 LCDM |
|---:|---:|---:|---:|---:|
| 1e8 | 3.4404e−8 | 3.4357e−8 | −0.010485 | −0.010248 |
| 1e9 | 1.5695e−7 | 1.5692e−7 | 0.000745 | 0.000787 |
| 1e10 | 7.2142e−7 | 7.2141e−7 | 0.021094 | 0.021072 |
| 1e11 | 3.3103e−6 | 3.3103e−6 | 0.028541 | 0.028551 |

The table uses 8 × 8 samples. At 1e12 solar masses the larger
sphere would extend outside both local grids, so the calculation
excludes this scale. At 1e10 the measured differences at L13 are
0.665 and 1.475 times their respective ensemble rms. The large
disparity precedes any QUMOND evolution. A change in the force law
alone cannot explain a comparison between runs with these two inputs.
The Newtonian control should use the identical baryon-only seed.
