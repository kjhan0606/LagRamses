# NGC 2403 six-ring pilot

Grammar 1749496 completed in 4 s with exit 0 on 2026-12-15. The archived script uses the revision in revision.txt and the two tables from 1324385. No snapshots were produced. Run sha256sum -c artifacts.sha256 here to verify the archived output.

The signed log-acceleration contrast near 1.47 and 2.37 kpc is 0.00283 dex in SPARC. Allowing each of six speeds to move within its quoted error gives an attainable interval of [-0.04477, 0.05066] dex. All four QUMOND and all 36 NFW predictions lie inside it. The independent-error linear estimate is 0.02146 dex. The interval has no assigned joint coverage.

| Stellar M/L | QUMOND (dex) | Central NFW (dex) |
|---|---:|---:|
| 0.50 | 0.03661 | 0.03247 |
| 0.70 | 0.03770 | 0.03596 |

Both central predictions exceed the measured contrast. Raising M/L narrows their separation while increasing both residuals. This retrospective pilot uses one force grid and one local statistic. It cannot rank gravity models or establish the preferred M/L for the full curve.

## Fixed 256 kpc resolution comparison for Paper I

The [Grammar job](../../tools/ngc2403_table2_mesh.sbatch) takes one
full Git revision. The [analysis](../../tools/ngc2403_table2_mesh.py)
uses the original FR02 gas and stellar profiles with the same
physical scale heights. The 64 kpc code unit spans one quarter of
the box. For each stellar mass-to-light ratio of 0.50 and 0.70,
repeat the 2048 cubed field calculation before the 4096 cubed
calculation. The cell widths are 125 and 62.5 pc. The existing
octant solver imposes reflection symmetry and periodic boundaries.
This comparison does not use adaptive refinement or evolve the disc.

Check all 64 archived Newtonian baryon, QUMOND and nominal halo
speeds at 125 pc within 0.000001 km/s. Preserve the six radii even
if the baryonic acceleration match changes. Verify the original
contrasts, weights and order of all nine halo cases. Compare
QUMOND minus NFW at each width and cross the mesh choices within
each halo. The central calibration has zero offsets at index four
starting from zero. Report the residuals on the 22 outer rings
separately. The two widths cannot establish a convergence order.
Changes include resampling the disc as well as solving the field.

One double precision octant at the finer width occupies 64 GiB.
The Newtonian potential and the source for the second solve coexist.
The request allows 256 GiB for the arrays, transient slabs and
transforms, 16 CPU cores and six hours. No snapshots, backups or
field cubes are written. Reserve 256 MiB for inputs and small
outputs. No result for the finer grid is implied by this plan.
