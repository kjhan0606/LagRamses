# Outer coverage and beam size constrain the same three apertures

Grammar 1759429 used 561fcc87 and the [fixed input register](../mhongoose_deep_inputs/README.md). All twelve files match the source checksums. No velocity images, spectra or cubes were read. The [two reductions](products/maps.csv) draw on the same underlying observations.

| Galaxy | Middle radius (arcsec) | Outer pairs in r00 at survey and ring centres | Outer pairs in r10 at survey and ring centres |
|---|---:|---|---|
| ESO 473-G024 | 72 | 2, 3 | 11, 11 |
| ESO 473-G024 | 88 | 0, 0 | 10, 10 |
| KKS2000-23 | 72 | 6, 0 | 11, 8 |

Each entry requires eleven pairs at all three rings for each centre. The major beams of 8.03 and 8.42 arcsec in r00 pass the respective 22.63 and 16.48 arcsec limits. Neither 26.47 nor 26.23 arcsec in r10 meets the relevant limit. [All three candidates fail](products/checks.csv). Preserve this result when checking the intermediate weighting as a separate exploratory analysis. Coverage concerns positive, labelled emission at nearest pixels. Gaps need not imply zero gas mass.

[Angular masks](products/rings.csv) · [Intermediate weighting files](../mhongoose_middle_inputs/files.csv)
