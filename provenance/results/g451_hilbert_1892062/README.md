# How evenly can 16 ranks divide the G451 QUMOND mesh?

Grammar job 1892062 read the two existing QUMOND checkpoints in
[snapshots.txt](snapshots.txt). It completed in 34 seconds with one CPU
and 300396 KiB peak RSS. The [reader](../../tools/g451_hilbert.py)
reproduced the owner of every oct on levels 1 through 12 at both
epochs. At step 480, the total of 6,928,501 octs and the smallest and
largest rank counts of 149,796 and 1,149,510 match the next restart log.

We estimated the boundaries once at redshift 58.832 and applied them
unchanged at redshift 48.982. The grid histogram follows
`hilbert_bounds_from_hist` in
[init_amr.f90](../../../patch/lagRamses/init_amr.f90).
The calculation uses the state diagram from
[hilbert.f90](../../../patch/cuRamses/hilbert.f90) and integer comparisons
to the interpolated cuts. The production restart preserves the saved
boundaries for the composite QUMOND solver.

| Boundaries | Peak / mean octs at 58.832 | Peak / mean octs at 48.982 | Peak / mean refined octs at 48.982 | Level cost ratio at 48.982 |
| --- | ---: | ---: | ---: | ---: |
| Saved | 2.65457 | 2.67699 | 3.56224 | 2.75268 |
| 65,536 bins | 1.03833 | 1.03774 | 1.58508 | 1.86026 |
| 524,288 bins | 1.00707 | 1.02960 | 1.53845 | 1.83059 |
| 4,194,304 bins | 1.00027 | 1.02960 | 1.53640 | 1.83053 |

Refined octs lie above level 8. The level cost ratio sums the largest
rank count on each active level, starting at level 8, and divides by
the corresponding sum of mean counts. This assumes a barrier after
each level, equal work per oct and no subcycling. A single set of cuts
can balance total counts while leaving individual levels uneven.

The existing 65,536-bin algorithm merits a short restart test before
adding more bins. No production settings changed. A timing comparison
would require identical start states, the same solver settings and
checks of the fields at matching positions after redistribution. The
counts alone cannot determine the cost of ghost exchange, composite
solves, memory use or wall time.

The [full counts](summary.json) include the level distributions and
leaf counts by rank. Check the archive with
`sha256sum --strict -c artifacts.sha256`.
