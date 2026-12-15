# DDO 133 fields at three stellar mass normalizations

Grammar array 1753409 used [revision e64beb7](https://github.com/kjhan0606/LagRamses/tree/e64beb7c31953de121d08bc3b3528dce2856a0fc)
and the [fixed comparison plan](../ddo133_mass_design/README.md).
The array ran at most four tasks concurrently. Each task requested
one CPU and 30 GiB. Each row below has four geometries in order,
P3 at 0°, P3 at 20°, Iorio at 0°, and Iorio at 20°.

| Tasks | Stellar M/L | Gravity fields | Validation |
| --- | --- | --- | --- |
| 0 through 3 | 0.5 | 48 | Original 15 rings and 64 azimuths |
| 4 through 7 | 0.3 | 48 | Native and interpolated samples |
| 8 through 11 | 0.7 | 48 | Native and interpolated samples |

The [input arrays](../ddo133_maps_1753106/README.md) retain the
geometry and gas while stellar masses scale by M/L divided by 0.5.
For each of the 144 density distributions the periodic reference
solver runs both Poisson solves. The three meshes and boundary
conditions follow the [original static calculation](../ddo133_field_1753130/README.md).
The comparison uses uniform grids. AMR boundaries, cosmological
evolution, and the dynamical response of the halo remain untested.

Each task reports masses and force checks in products/checks.csv.
The baseline checks compare individual inward Newtonian and QUMOND
accelerations with the archived values at M/L 0.5. The tolerance
combines a relative term of 1e-10 with an absolute term of 1e-23 m/s².
The angular checks compare means over 64 and 256 directions.

The original task directories are
`/gpfs/kjhan/RAR_QUMOND/analysis/ddo133_mass_1753409_N`, where N is
the task index. The full manifest in each subdirectory also covers
products/planes.npz on GPFS. The arrays contain the central 10 kpc
square of the midplane force and the radial means in m/s² at steps
of 0.5 arcsec. The repository retains the checks and hashes. Verify
the local subset inside each numbered directory with
`grep -v 'planes.npz' artifacts.sha256 | sha256sum -c -`.
No snapshots or measured speeds entered the calculation.
