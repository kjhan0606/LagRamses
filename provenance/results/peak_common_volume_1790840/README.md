# Resolved gas and CDM around l_PP at z = 98.25

Grammar 1790840 ran revision a1dfaf36 in 44 s. It read the QUMOND
snapshot from 1782177 and the ΛCDM snapshot from 1782345. The scale
factor was 0.01007596192292711 at QUMOND step 8 and ΛCDM step 9.
The common radius was 378.632 comoving kpc/h or 5.653 proper kpc.

| Quantity | ΛCDM | QUMOND |
|---|---:|---:|
| Enclosed gas mass (solar masses) | 4.90659 × 10⁹ | 4.60056 × 10⁹ |
| Gas overdensity relative to the cosmic mean (%) | 6.73049 | 0.07375 |
| Number of fine CDM particles | 1,103,277 | No CDM |
| Distance to closest coarser leaf (comoving kpc/h) | 1143.88 | 1162.30 |

A fine CDM particle has a mass of 24,775 solar masses in the recorded
units. The millionth lies at 366.35 comoving kpc/h. The nearest heavier
particle is 1122.08 comoving kpc/h away. The gas fraction in ΛCDM is
0.15219. Doubling the quadrature order changes the dimensionless gas
contrast by 1.50 × 10⁻⁸ in ΛCDM and less than 10⁻¹³ in QUMOND.
The transfer functions and backgrounds differ. This comparison cannot
attribute the excess gas at l_PP to the gravity law alone.

## Measurement

For a box of side 100 comoving Mpc/h the radius is
(3 × 10⁶ / 4π)^(1/3) times the L14 cell width. The sphere would
contain one million particles at the mean CDM density for uniform
L14 sampling. Both models use this same volume centred at the
registered initial position. It does not move to a density maximum.

The code checks all seven CDM mass classes against the ΛCDM reader.
It counts L14 centres inside the sphere. It also measures the
distance to the millionth nearest L14 particle. The geometric limit
is the shortest distance to any coarser CDM particle centre or to
any part of a coarser leaf cell in either calculation. All distances
use periodic boundaries.

For each gas field the code requires a complete 128³ cube of L14
leaves with tracer fraction above one half. It integrates the density
with partial cell volumes, using 8² and 16² transverse samples and the
vertical chord length. It normalizes each estimate to the analytic
spherical volume. The recorded snapshot units convert the gas mass to
solar masses. The gas contrast is relative to the mean baryon density
of each cosmology. The quantity labelled gas_fraction is the ratio
of gas to gas plus CDM mass inside this sphere in ΛCDM.

The geometric test does not constrain coarse mass assignment or the
force error at an AMR interface. A fixed sphere is not a bound halo.
Gas cells are not stellar particles. A galaxy census and force tests at
the radii of the rotation curve remain necessary.

## Other snapshots

| Site | Approximate z | Analysis job | Dependency |
|---|---:|---:|---:|
| q_PP | 98.25 | 1790843 | 1790530 |
| l_PP | 48.98 | 1790844 | 1790795 |
| q_PP | 48.98 | 1790845 | 1790796 |

These are submissions only. Each uses the same revision, one CPU,
8 GiB and up to 20 minutes. None writes a new snapshot or backup.
Check the compact data here with `sha256sum --strict -c artifacts.sha256`.
The original manifests and links are in
`/gpfs/kjhan/RAR_QUMOND/analysis/peak_common_volume_1790840`.
