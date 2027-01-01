# Angular momentum of the G451 gas at redshift 48.982

Grammar [job 1898087](accounting.psv) measured both [snapshots](snapshots.txt)
at the same expansion factor. We followed the gas tagged in the padded
initial region. The tracer includes the buffer around the target. We
subtracted the mass centroid and bulk peculiar velocity separately in
each model. Neither snapshot contains stars or black holes.

| Model | Specific angular momentum (kpc km/s) | RMS radius (proper kpc) | Expansion rate of the RMS radius in units of H | Shear projection | Gain in explained velocity variance |
| --- | ---: | ---: | ---: | ---: | ---: |
| ΛCDM | 14.264 | 29.512 | 0.97908 | 0.96895 | 6.79 × 10⁻⁶ |
| QUMOND | 8.975 | 30.016 | 1.00432 | 1.000019 | 8.98 × 10⁻¹¹ |

Both regions gained specific angular momentum since [redshift 58.83](../g451_shear_1898023/),
when the values were 10.901 and 3.862 kpc km/s. Both regions still
expand in proper coordinates. The radius grows more slowly than the
Hubble flow in ΛCDM and faster in QUMOND.

An elongated region can carry angular momentum under shear alone.
We used the [linear velocity fit](../../tools/g451_shear.py) to separate
shear from rigid rotation. Column five gives the projection of the
angular momentum from shear along the measured vector, divided by
the measured magnitude. In QUMOND the rotational contribution points
slightly against the total, so the projection exceeds unity. The last
column gives the fractional gain in explained velocity variance when
we allow rotation and refit the gradient. The fractions refer to total
peculiar velocity variance after subtraction of the bulk motion.

Requiring the tag to account for at least 99 per cent of the gas mass
in each cell gives gains of 4.79 × 10⁻⁶ in ΛCDM and 1.31 × 10⁻⁹ in
QUMOND. The full [fits](fits.json) and [table](fits.csv) give both
selections. The small gain describes the entire patch. Local rotation
requires an independent test such as the [kinematics on rings](../g451_centre_rings_1860326/).
Neither angular momentum nor a linear gradient supplies a circular
speed. The two cosmologies also differ in their initial gas fields,
expansion rates and matter content.

## Recovery at redshift 39

[Job 1898088](accounting.psv) was cancelled before execution. The
earlier script still selected ΛCDM writer 1804895. The updated
[script](../../tools/g451_shear.sbatch) requires both writer IDs and
checks the exact pair against the verified list from the joint analysis.
The [selection checks](z39/selection.log) used small lists of paths
and the previous pair. The two final negative tests changed a writer
marker and corrupted the list, respectively.

[Job 1919604](z39/registration.json) waits for paired analysis 1914530,
which uses ΛCDM writer 1913267 and QUMOND writer 1910324. Job 1919605
then combines the measurements with jobs 1898023 and 1898087. Each
analysis reads existing outputs and writes no simulation dumps. Both
scripts matched the copies stored by Slurm. The earlier measurements
used identical estimator sources. The duplicate QUMOND entry at
redshift 48.982 agreed exactly between the two tables. No redshift
39 pair was available at registration.

Run `sha256sum --strict -c local.sha256` in this directory to verify the
archive. The parent and input manifests refer to the Grammar run.
