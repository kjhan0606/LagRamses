# DDO 133 radial flux and boundary test

Grammar job 1754164 used [revision 155388b](https://github.com/kjhan0606/LagRamses/tree/155388baf93237803dbec10967cd20f7542b891c).
The [corrected tracer](../ddo133_tracer_1754110/README.md) uses the
observed mass maps and a fitted radial density profile in a prescribed
force field. The domain extensions extrapolate that fit. No observed
velocity data enter. The comparison uses 62.5 pc gravity cells,
1 arcsec gas spacing and 128 azimuths. The three radial ranges are
88–186, 76–198 and 64–210 arcsec.

## Controlled change

Job 1754132 stopped at the Courant limit. Job 1754144 retried rejected
steps with two half steps before committing either the state or the
torque. The widest annulus still exceeded the 0.65 limit at 90.217 Myr
after ten bisections. The [failure table](products/failures.csv)
records a replay of this failure, including the cell with the largest
advective frequency in the last accepted state.

The original radial flux diffuses jumps of the conserved state after
subtracting the circular equilibrium. The alternative constructs two
states at one common face equilibrium. Each face density equals the
geometric mean of neighbouring equilibrium densities multiplied by
the local density ratio. Each tangential velocity adds the local
velocity perturbation to the mean equilibrium speed. The radial
velocity carries over unchanged. Both states use the face radius
for angular momentum. The resulting Rusanov flux subtracts the common
equilibrium pressure. Both schemes retain the same sources, wall
conditions and azimuthal flux. No density floor is imposed.

## Results

At 90.217 Myr in the original QUMOND run the inner wall cell at
64 arcsec and azimuth index 42 reached 9.91e-6 of its initial density.
The radial speed exceeded 51000 km/s. This is a numerical failure.
The new scheme completes 120 Myr. In the widest QUMOND run the final
cell density ratios span 0.040–21.91 and the largest absolute radial
speed is 9.18 km/s. The large density range still warrants tests
of boundary conditions. The [audit](products/audit.csv) gives the
zero-forcing and full-forcing controls.

The [changes](products/changes.csv) are Euclidean norms in km/s of
changes in the complex six-ring [QUMOND minus DC14 third harmonic](products/rings.csv).
The scheme column compares both radial fluxes on the same domain
when both solutions exist. The wall column compares each extension
with the previous domain using the new flux. The inner column uses
only the central four rings.

| Myr | Flux change on original domain | First extension | Second extension | Second extension, central four |
|---:|---:|---:|---:|---:|
| 30 | 0.0097 | 0.0010 | 0.00001 | 0.00001 |
| 60 | 0.0465 | 0.1607 | 0.0267 | 0.00065 |
| 90 | 0.0674 | 0.3789 | 0.1327 | 0.0531 |
| 120 | 0.0521 | 0.6717 | 0.1247 | 0.0934 |

The second extension reduces the change at 120 Myr but leaves a
measurable dependence even in the central four rings. Moving both
walls also changes the extent of the extrapolated gas profile.
The late-time template therefore needs independent tests of the
radial gas model and boundary treatment before gravity inference.
