# Do the six ΛCDM regions sample dense, slowly expanding gas in both models?

At redshift 58.83 about half of each box meets both criteria. Within
the six original regions, however, the fraction is 69.73% in ΛCDM and
1.22% in QUMOND. In the QUMOND map only Group 503 contributes, both
at this epoch and at redshift 48.98. Using these six regions alone
would sample markedly different environments early in this realization.

| Model | Redshift | Centres in the six regions meeting both criteria | Fraction inside | Fraction in box | Translations with fewer such centres |
| --- | ---: | ---: | ---: | ---: | ---: |
| ΛCDM | 58.83 | 9,884 | 69.73% | 46.70% | 98.01% |
| QUMOND | 58.83 | 173 | 1.22% | 49.41% | 2.46% |
| QUMOND | 48.98 | 336 | 2.37% | 49.44% | 2.74% |

The denominator inside the regions is 14,174 aperture centres. Each
centre carries equal weight. Overlapping spheres share gas. No sphere
in any map contracts on this scale. The minimum expansion rate in the
latest QUMOND map is still 0.828 times the Hubble rate.

| Group | Trace cells | ΛCDM at 58.83 | QUMOND at 58.83 | QUMOND at 48.98 |
| --- | ---: | ---: | ---: | ---: |
| 434 | 2,196 | 1,547 | 0 | 0 |
| 451 | 2,015 | 1,300 | 0 | 0 |
| 470 | 2,334 | 1,558 | 0 | 0 |
| 487 | 2,563 | 1,986 | 0 | 0 |
| 503 | 4,296 | 2,931 | 173 | 336 |
| 1059 | 770 | 562 | 0 | 0 |

The difference depends on the selection. Requiring a local maximum
leaves seven of 5,556 peaks in the ΛCDM regions and none of seven
in QUMOND at the common epoch. Fully 99.45% of translations miss all
seven QUMOND peaks. With cuts on both the densest tenth and the slowest
expanding tenth of each map, we find 1,089 ΛCDM centres and zero QUMOND
centres. Here 32.16% of translations give zero QUMOND centres. The
percentiles in the first table apply only to the broader selection.

Keep G451 as a comparison of common initial locations. For a study of
disc environments, select additional regions in each model independently
and follow the union in both. The counts cannot identify the best site
for a future disc or isolate the effect of changing gravity. Initial
perturbations, matter content and expansion also differ between models.

## What the six regions sample

We used the six [collisionless selections](../target_overlap_1801612/targets.csv)
without their padding. We shifted every initial cell by the same periodic
offset (−110, 98, 56) and recovered all 2,015 positions of the original
G451 trace. The regions cover 14,174 distinct cells on the 256³ grid.
Each map comes from a single G451 zoom. Other sites generally have coarser
native resolution. We averaged mass and momentum onto the parent grid
before comparing the regions at fixed comoving coordinates. Gas can
move across these positions. These measurements do not track descendants
and cannot stand in for six separate hydrodynamic zooms.

We applied the [earlier definition](../../g451_gas_peaks_selection.md)
at radius 0.390625 comoving Mpc/h. Each peak exceeds the cosmic mean
and every neighbouring aperture average within this radius. Its gas
expands more slowly than the background. Physical contraction would
require a negative fractional rate. We also counted all centres that
exceed the mean density and expand more slowly than the background,
regardless of local rank. For a sensitivity check we required both high
density and slow expansion in the most extreme 10 or 1 per cent of
each map separately.

To assess the effect of the small volume, we shifted the six regions
together through all 16,777,216 periodic integer offsets. This preserves
their relative positions and the clustering of gas within each map.
It breaks the correspondence to the initial phases. The offsets are
correlated and supply a geometric reference within this realization.
They do not measure the scatter between realizations.

## Reproduction

Grammar job 1894291 read three checkpoints and produced no simulation
outputs. The [script](../../tools/g451_six.py) checks direct sums at one
position per region, the extrema and volume counts from the
[earlier analysis](../g451_box_expansion_1885302/), and both peak counts
at the shared epoch. It verifies the sum over translations and compares
three offsets to direct counts. See the [full measurements](sampling.json)
and [batch script](job.sbatch). The input manifest refers to the original
analysis directory on Grammar.
