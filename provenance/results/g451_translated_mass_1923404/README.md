# Does bulk motion explain the gas mass changes in Group 451?

Between redshifts 99 and 48.982, the gas mass changed in opposite
directions in the [original 2,015 comoving cells](../g451_pair_update_1890162/).
Translating the region by the displacement of the gas centroid
reduces the difference from 2.484 to 2.361 percentage points.
The signs also persist when both regions undergo the same shift.

| Translation of the sampling region | ΛCDM (%) | QUMOND (%) | ΛCDM minus QUMOND (percentage points) |
| --- | ---: | ---: | ---: |
| None | +2.060 | −0.424 | 2.484 |
| ΛCDM displacement in both models | +1.939 | −0.417 | 2.357 |
| QUMOND displacement in both models | +2.003 | −0.421 | 2.424 |
| Each model's own displacement | +1.939 | −0.421 | 2.361 |

We also tested the 175 cells traced from particles inside the
outermost NGC 2403 radius for all five choices of halo centre in
the collisionless ΛCDM parent at redshift zero. With the separate
translations, the mass rose by 9.659% in ΛCDM and fell by 0.412%
in QUMOND. Selection in ΛCDM can favour growth in ΛCDM. The inner
cells belong to the full region and do not supply an independent
sample.

## Measurement

We used the [initial centroid](../g451_tracer_1891778/history.json)
of the passive scalar in the original level-12 zooms. The scalar
marks gas in the traced cells and in a surrounding buffer. The
[measured displacement](result.json) of the tracer sets the translation
in comoving coordinates. We kept the shape and orientation of the
region fixed and integrated **all** gas in each translated cell.
We assumed uniform density inside each AMR leaf and weighted the
density by the volume of intersection with each cell. Every cell
recovered one parent volume. At zero displacement the individual
masses agree with the [earlier table](../g451_pair_update_1890162/sample.csv.gz)
to the specified tolerance.

Each percentage uses the initial mass in the same unshifted region
of the corresponding cosmology. The test measures sensitivity to a
rigid translation. Gas can cross the moving boundary. The regions
can also shear and expand. The zooms differ in initial density and
velocity, expansion history, matter content, and gravity. The
comparison cannot isolate the gravity law or establish galaxy formation.

## Verification

[Grammar job 1923404](slurm.psv) used two CPUs for 34 seconds. The
[script](job.sbatch) verified both checkpoints before reading the
two snapshots. The job wrote no snapshots or backups. The
[tests](tests.log) include direct geometric intersections on a
mixed grid. The [per-cell table](cells.csv.gz) gives mass in units
of the homogeneous baryon mass of one base cell. The first letter
identifies the field and the final letter identifies the shift.
Run the following commands from the archive to verify the mass
ratios with independent sums.

```bash
set -eo pipefail
sha256sum --strict -c bundle.sha256
python3 -IsB verify.py | cmp - summary.txt
```
