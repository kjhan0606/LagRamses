# DDO 168 model rankings depend on inclination

Grammar job 1756823 matched all 384 pairs across 256³ and 512³. Holding
all other choices fixed on the fine grid, changing inclination across
46.5, 57, 63 and 69 degrees reverses the sign of the pixel RMS difference
in 88 of 96 groups. The median span is 0.140 km/s. Changing position
angle over 89.7, 95.5 and 101.3 degrees reverses the sign in 23 of 128
groups with a median span of 0.026 km/s. Changing only the grid reverses
2 of 384 rankings. The angle ranges and number of levels differ, so these
counts do not estimate relative variances.

## QUMOND minus NFW pixel RMS at PA 95.5 degrees

Fine grid results in km/s. The last column counts pairs where the combined
streaming and circular correction improved the middle prediction for both
models on both grids, out of 32 per row.

| Tilt | Minimum | Median | Maximum | Both improved |
|---|---:|---:|---:|---:|
| 46.5° | 0.1072 | 0.1290 | 0.1513 | 8 |
| 57° | 0.0688 | 0.0893 | 0.1179 | 32 |
| 63° | 0.0161 | 0.0321 | 0.0611 | 32 |
| 69° | −0.0337 | −0.0134 | −0.00003 | 10 |

At 69 degrees all 32 fine-grid comparisons at this PA favour QUMOND.
The largest difference is only 0.034 km/s against 4.76–7.04 km/s
individual RMS errors. At 63 degrees and PA 89.7 degrees, all 15
QUMOND wins use natural weighting. In 16 of those 32 settings, the
grid shift reaches or exceeds the fine-grid separation. A favourable
ranking alone cannot identify a gravity signal here. Treat this
galaxy as a geometry and velocity modelling test. The baseline
uses one prescribed halo and cannot rank the full cosmological models.

## Reading the tables

[Paired rows](products/paired.csv) hold QUMOND minus baryons plus NFW
errors for each geometry, H I map and reduction variant. Negative favours
QUMOND. Pixel uses the RMS across observed middle-ring positions in km/s.
Joint uses the four odd harmonics. Centred removes the mean residual.
Raw omits the fitted twofold flow and affine rotation correction.
The gain for each model is raw minus corrected pixel RMS. Both_gain
requires positive gain in both models at both resolutions. It diagnoses
whether the added freedom helps both templates on these data. It must
not be used as a selection rule for a discovery sample.

In the [group summary](products/summary.csv), q_lower counts smaller
QUMOND pixel errors at 512³. The na and valid counts restrict this
to natural weighting and valid support respectively. Ranking_flips
counts changes between the two grids. Shift_ge_gap counts pairs where
the shift in the signed difference equals or exceeds its fine-grid
magnitude. This is a sensitivity measure. Two grids cannot bound
the continuum error.

The [one-variable comparisons](summary.txt) fix all remaining settings
and vary the listed axis. Sign changes require both signs within a group.
The median span measures max minus min of the signed difference across
that axis in km/s. These groups reuse one galaxy. The tested ranges,
number of levels, and ring membership depend on the axis. There are
no independent trial counts or calibrated odds here.

[Coarse inputs](../ddo168_orient_1756772/README.md) ·
[Fine inputs](../ddo168_finepa_1756806/README.md)
