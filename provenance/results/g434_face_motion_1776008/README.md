# Normal velocity and acceleration across the outer refinement interface

Grammar 1776008 measured four consecutive parent cells for each
of the [6,326 interfaces](../g434_faces_1775895/) in both models
and at both epochs. We used the same coordinates for the uniform
controls. Each cell has complete leaf coverage. The reconstructed
density changes match the earlier data to within the registered
tolerance. Velocities and accelerations are mass-weighted and
projected along the outward normal. Thermal pressure is averaged
by volume and divided by the box mean gas density.

These ratios compare the RMS step across the interface to the
pooled RMS of the two adjacent steps at z = 85.87.

| Field | QUMOND zoom | QUMOND uniform | Newton zoom | Newton uniform |
|---|---:|---:|---:|---:|
| Density | 2.770 | 0.970 | 2.578 | 0.974 |
| Thermal pressure | 2.755 | 0.969 | 2.464 | 1.013 |
| Normal velocity | 1.017 | 0.997 | 0.981 | 0.983 |
| Normal acceleration | 1.028 | 0.996 | 1.014 | 1.000 |

Density and pressure already show enhanced steps at z = 94.52.
Normal acceleration and velocity show no comparable enhancement
at either endpoint. Test gas transport with an initially uniform
density before changing the force operator. Two snapshots cannot
resolve intermediate forces or the Riemann flux through each face.
The alignment entries are uncentred cosines, not correlations
after mean subtraction. The analysis does not measure a galaxy RAR.
