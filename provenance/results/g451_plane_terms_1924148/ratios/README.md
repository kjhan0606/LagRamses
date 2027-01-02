# How much acceleration does QUMOND recover at the ΛCDM peak?

Grammar [job 1924221](accounting.psv) used the same ΛCDM gas distribution
for the three calculations described in [the method](../ratios.md).
At 8 proper kpc, every sampled plane gave a larger inward median under
QUMOND than under Newtonian gravity for gas alone. Adding CDM to the
Newtonian source gave the largest median on every plane. Both epochs,
both meshes and all three sets of azimuths gave the same ordering.
At 16 proper kpc some planes reached or exceeded the Newtonian total.

For each plane we divided the QUMOND median by the Newtonian median
including CDM. The [table](ratios.json) gives quantiles weighted by solid
angle. The values below use the 512³ periodic mesh, 576 normals and 128
azimuths. The last column requires the strict ordering above on both
meshes and all three azimuth sets. The fractions refer to directions,
without weighting by the abundance of galaxies.

| Redshift | Proper kpc | 10th percentile | Median | 90th percentile | Stable ordering |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 48.98 | 8 | 0.638 | 0.707 | 0.762 | 100% |
| 48.98 | 12 | 0.651 | 0.748 | 0.862 | 98.41% |
| 48.98 | 16 | 0.670 | 0.744 | 0.880 | 95.82% |
| 39 | 8 | 0.696 | 0.788 | 0.840 | 100% |
| 39 | 12 | 0.752 | 0.812 | 0.893 | 99.49% |
| 39 | 16 | 0.746 | 0.837 | 0.975 | 91.26% |

At 8 proper kpc the median over orientations increased between the
outputs. The median rose from 0.727 to 0.807 on the 256³ grid with 576 normals and
from 0.705 to 0.789 on the 512³ grid with 144 normals. In contrast,
the ratio in the plane perpendicular to the gas angular momentum
decreased. Each output uses the local gas spin and the gas peak at
the corresponding epoch. The comparison does not isolate a cause of
the change. The gas has yet to form a stellar disc. The calculation
excludes homogeneous deceleration and measures peculiar acceleration
relative to the centre.

The [independent check](crosscheck.txt) reproduced the 120 earlier
medians and checked all 72 quantiles of the QUMOND to total ratio.
Run the following from the parent directory. The job manifest refers
to the original paths under
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_gas_gravity_1924221`.
Both output plots match the [previous figure](../figure/) byte for byte.

```sh
python3 -IsB crosscheck.py ratios/ratios.json
cmp measured/fractions.csv ratios/fractions.csv
(cd ratios && sha256sum --strict -c bundle.sha256)
```
