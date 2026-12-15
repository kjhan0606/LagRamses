# DDO 154 pressure correction and radial error correlations

Grammar job 1751158 ran on grammar015 for three seconds and returned
COMPLETED with exit code 0:0. Slurm allocated one CPU and 2 GiB.
The batch step recorded MaxRSS of 100536 KiB. The runner verified
the input manifest and wrote no snapshots or backups. We verified
both manifests on Grammar and the result digest after copying.
The [original output](vertical.json) uses [job 1749741](../ddo154_force_grid_1749741/profile.json).
The CSV files transcribe fields from joint_pressure without refitting.

Reproduction on Grammar uses the recorded revision and explicit resource
overrides from the lagRamses checkout.

```sh
sbatch --cpus-per-task=1 --mem=2G --time=00:05:00 --job-name=rar-ddo154-press provenance/tools/ddo154_vertical.sbatch 70543cc7a1913025745ab75d5848d041463a9775 --pressure-only
```

## Common correction at all seven rings

Use the 120 to 300 arcsec rings at 4.04 Mpc. The fixed stellar mass to
light ratio is 0.5. Only the nominal halo changes between the SPARC and
Zhang assignments. Compare against the same QUMOND field at fixed gas
height and grid. Interpolate log speeds from rotation to circular speed
with a fraction x and mix the two circular log acceleration covariances.
The [common intervals](common.csv) record strict preference across four
grids and every convex mixture. Empty bounds denote empty intervals.
The sufficient and necessary intervals use the signed numerator margin
and subdivision described in the [method](../../rar_zoom_equal_gbar.md#ddo-154-bend-ordering-under-correlated-errors-and-partial-pressure-support).
The [plot](../../tools/plot_ddo154_mixture.py) displays sufficient intervals.

* At 0.20 kpc both nominal NFW haloes give smaller distances for all x,
  both for the shape and for the bends.
* At 0.65 kpc the SPARC halo gives smaller shape distances for all x.
  QUMOND gives smaller bend distances at x ≥ 0.85.
* At 0.65 kpc the Zhang halo gives smaller shape distances at x ≤ 0.58
  and QUMOND at x ≥ 0.92. The upper boundary of uniform NFW preference
  lies between 0.58517 and 0.58522. The limiting covariance is interior
  on the 512³ grid in a 64 kpc box. No x favours QUMOND uniformly in
  the bends for the Zhang halo.

## Source of the shape ordering

The [component table](components.csv) lists signed differences of squared
NFW and QUMOND residuals. Positive values favour QUMOND. The four blocks
are the slope in log radius, the incremental quadratic term, two balanced
bends, and two remaining coordinates. The whitening and projection are
specified in [shape_components](../../tools/ddo154_column.py). The slope
is measured after removing a constant. Dropping the slope permits a
separate linear trend in each model. The remaining distance differs from
the original primary statistic.

Across the 64 rows the quadratic term is below −1.57, the bends below
+0.020, and the remainder below −0.11. The sum after removing the slope
is below −1.66. Each component is affine in x at fixed covariance, so
the bound holds for every x at both covariance endpoints. No assertion
about the slope removal at intermediate covariances follows.

## Radially varying correction

The [window table](windows.csv) starts from the corrected speeds and
restores a common fraction of the log change towards measured rotation
within one contiguous interval. The restored fraction increases in the
opposite direction to x. The two speed columns give the largest absolute
speed change in the interval at the two indicated bounds. The runner
tested all 28 intervals. The CSV includes only nonempty ranges with agreement
across four grids and the two covariance endpoints. Each test retains
all seven rings and refits the normalization.

At 0.65 kpc and the SPARC assignment, reducing the innermost speed by
more than 0.57739 km/s up to 0.86 km/s reverses the corrected shape
ordering towards QUMOND, subject to rounding at the open boundary.
With the Zhang assignment, reducing the outermost speed by more than
0.77176 km/s up to 2.30 km/s reverses the ordering towards NFW.
At 0.20 kpc no single ring suffices for a unanimous reversal.

With free log fractions at the seven rings, the same two extreme
profiles give opposite shape rankings for both heights and both
assignments at all eight grid and covariance combinations. Fractions
(0,0,0,1,1,1,1) favour QUMOND and (1,1,1,0,0,0,0) favour NFW in the
direction of x. The optimized profiles need not follow gas equilibrium.
The intervals are conditional sensitivity checks on one observed galaxy.
No probability or preference over the fitted NFW family follows.
