# Cost of expanding the halo family at fixed acceptance radii

Grammar 1755279, 6868d13. All 48 original expanded-library count vectors matched [the withheld test](../ddo133_blindhalo_1755272/README.md). We added the P3 cap30 templates first and then the P3 cap100 templates, keeping both centres in the original set and holding the four fold-specific thresholds fixed. Each entry counts unique QUMOND decisions per 144 paired placements using the full third harmonic.

| Injected | Weighting | Myr | Original | +30% | +both |
|---|---|---:|---:|---:|---:|
| High contrast | Robust | 35 | 32 | 25 | 8 |
| QUMOND | Robust | 35 | 107 | 101 | 89 |
| High contrast | Natural | 35 | 9 | 8 | 6 |
| QUMOND | Natural | 35 | 63 | 63 | 62 |
| High contrast | Robust | 85 | 0 | 0 | 0 |
| QUMOND | Robust | 85 | 121 | 121 | 107 |
| High contrast | Natural | 85 | 5 | 5 | 1 |
| QUMOND | Natural | 85 | 137 | 137 | 136 |

Adding candidates can only convert unique QUMOND labels into joint acceptance at fixed radii. At 35 Myr with robust weighting, 24 false and 18 correct unique labels become ambiguous. The 93 unique halo identifications after expansion include cases that previously matched neither family. After detrending, 139/144 QUMOND injections allow both families under the same conditions.

The two test ages lie between template ages on the same simulated tracks. Once both profiles enter the template set, this is a within-model recovery check. Separate galaxies and independently constrained halo histories remain necessary. [All counts](products/paired.csv)
