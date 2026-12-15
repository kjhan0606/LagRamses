# Intermediate resolution leaves gaps in the outer H I apertures

Grammar 1759448 ran revision 7d801c0a on the [six registered files](../mhongoose_middle_inputs/files.csv) with the same ray masks, centres and three candidate triples as the [two original reductions](../mhongoose_deep_1759429/README.md). This follow-up uses another weighting of the same observations. Observed velocities remain sealed.

The r05_t00 [major beam widths](products/maps.csv) of 13.61 and 14.42 arcsec meet the conservative limits for ESO 473-G024 and KKS2000-23 respectively. None of the three triples has complete coverage.

| Galaxy | Radii (arcsec) | Outer pairs at survey centre | Outer pairs at ring centre |
|---|---|---:|---:|
| ESO 473-G024 | 40, 72, 104 | 7 | 7 |
| ESO 473-G024 | 56, 88, 120 | 0 | 1 |
| KKS2000-23 | 40, 72, 104 | 9 | 3 |

The [angular masks](products/rings.csv) encode the eleven pairs from negative to positive angle about the major axis. For KKS2000-23 the [middle ring](products/checks.csv) also loses six pairs at the ring centre. Exclude these apertures from the fixed comparison. The failures concern tracer support under the selected beam and sampling rules. They cannot rank gravity models. A different spacing or an incomplete-coverage estimator would require a new design and independent validation.
