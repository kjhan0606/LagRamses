# Group 451 at redshift 48.982

Neither zoom has formed stars or a rotation-supported gas disc.
[Grammar 1890162](job.sbatch) compared output 00004 from jobs 1804836
and 1804835 at a common scale factor of 0.020007157295234. The elapsed
proper times differ because the expansion histories differ.

| Measurement | ΛCDM | Baryon-only QUMOND |
| --- | ---: | ---: |
| Coarse step | 772 | 621 |
| Myr since redshift 99 | 31.55 | 79.75 |
| Cumulative stellar births | 0 | 0 |
| Sink particles | 0 | 0 |
| Highest hydrogen density for star formation in tagged gas (cm⁻³) | 0.05480 | 0.02398 |
| Fraction of the density threshold | 1.14% | 0.50% |
| Finest occupied level in tagged gas | 12 | 12 |
| Rings with mean rotation above both random and radial speeds | 0 of 12 | 0 of 24 |
| Gas mass change since redshift 99 in the initial volume | +2.060% | −0.424% |
| Gas mass change since redshift 58.832 in that volume | +0.672% | −0.241% |

The [birth criteria](measurements.json) require a hydrogen density
of at least 4.807 cm⁻³ at this epoch and refinement to level 20.
Neither condition holds in the tagged region. The [mass history](../zoom_mass_history_1804861/)
checks the elapsed times and stellar inventories separately.

## Gas flow and rotation

At the [previous common epoch](../g451_pair_update_1872055/) the two
simulations also differed in the sign of the mass change. In the current
interval 1,117 of the 2,015 original cells gained gas in ΛCDM and none
did in QUMOND. Gas crosses the fixed comoving boundaries. The initial
density contrast in this volume has opposite signs in the two models.
The [translated volumes](../g451_translation_1898949/) show why the
direction of gas flow alone cannot isolate the force law.

Within 11.58 proper kpc of G451 the instantaneous expansion rate of
the gas, divided by the model Hubble rate, was 0.9354 in ΛCDM and
1.0061 in QUMOND. The lowest ratios among the 256³ overlapping
[apertures](../g451_box_expansion_1885302/) were 0.8312 and 0.8283.
All are positive. The gas can gain mass through a fixed boundary
while the material currently inside is still expanding.

We tested six proper radii from 0.25 to 8 kpc around each distinct
centre. On all 36 rings the magnitude of the mean azimuthal velocity
fell below both the rms radial velocity and the azimuthal dispersion.
The [circulation measurement](../g451_circulation_1895565/) checks
this result using arcs at the cell boundaries. The [environmental
comparison](../g451_envnext_1895029/) measures the Newtonian field
of exterior matter. The rings share the same target. They do not
supply independent galaxies or a radial acceleration relation.

## Computing time

Over the last four and twelve updates the [measured costs](report.json)
were 217.7–219.0 s in ΛCDM and 441.2–442.6 s in QUMOND. At those
rates the next interval to redshift 39 requires about 248 and 158
updates, respectively, or 15.0–15.1 and 19.36–19.42 hours of
integration. These estimates exclude waiting, restart overhead and
output. The [earlier forecasts](../g451_budget_1890312/) illustrate
the sensitivity to the cost per update. They cannot date the onset of
star formation.

The [cell masses](sample.csv.gz) provide the starting point for the
next pair. The [snapshot list](snapshots.txt) records the two inputs.
Run `sha256sum --strict -c artifacts.sha256` in this directory to
check the compact archive. The input and source manifests refer to
the original run directories.
