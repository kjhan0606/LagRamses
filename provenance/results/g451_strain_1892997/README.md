# Proper expansion at the fourth common output of G451

Grammar 1892997 completed the [earlier series](../g451_strain_1892871/)
at redshift 48.982113. The [two files](pairs.txt) contain no stars or
black holes. The same 6,729,600 centres in the registered region have
complete velocity differences at all three offsets in both models.

| Offset in level-12 cells | Minimum principal rate / H in ΛCDM | Minimum principal rate / H in QUMOND |
| ---: | ---: | ---: |
| 1 | 0.210408 | 0.995076 |
| 2 | 0.319425 | 0.995076 |
| 4 | 0.448683 | 0.995076 |

The [principal rates](rates.json) are positive in all three directions
at every sampled centre. Material there still separates along each
principal axis. In ΛCDM the slowest separation falls from 0.434 H at
redshift 58.832 to 0.210 H at the finest offset. These minima can occur
at different positions. The gradient measures local deformation and
excludes rigid rotation. The [ring analysis](../g451_circulation_1895565/)
separately found no rotational support. The two runs differ in their
initial perturbations, background, matter content and gravity.

The input and source manifests were checked on Grammar. Run
`sha256sum --strict -c artifacts.sha256` here for the compact records.
The [accounting](accounting.psv) also identifies the cancelled redshift
39 comparison. Its original ΛCDM input failed the thermal check.
