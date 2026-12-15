# Resolution and centre sensitivity of the external-field test

Grammar 1756008 at aa7dec8 compares the [125 pc](../rar_angle_efe_1755896/README.md) and [62.5 pc](../rar_efe_fine_1755982/README.md) calculations on identical rings. Positive minus negative field gives the signed difference of circular-equivalent speeds computed as sqrt(radius times ring-mean inward acceleration) on the unmodified maps. The high field has Newtonian magnitude 10^(-2.194) a0. All directions are hypothetical and the amplitude is a stress test for DDO 133.

| Galaxy and axis | Peak absolute difference at 125 pc | Peak at 62.5 pc | Largest pointwise change |
| --- | --- | --- | --- |
| DDO 133 y | 0.399–0.405 | 0.401–0.410 | 0.00963 |
| DDO 168 x | 0.093–0.094 | 0.094–0.095 | 0.00129 |

All values in km/s. Ranges span two H I weightings of the same galaxy. On the coarse grid a [125 pc aperture displacement](../rar_efe_centres_1756002/README.md) along the selected axis changes the profiles by up to 0.186 and 0.061 km/s respectively. The coarse-grid centring test and original-centre refinement test vary one factor each. Their interaction remains untested.

The odd statistic is half the log10 acceleration ratio. The DDO 168 bend in the full log ratio uses the middle ring minus linear interpolation between the endpoints. At high x on the fine mesh it is −0.000039 dex for natural and +0.000068 dex for robust weighting. Its sign remains sensitive to map weighting.

The flip columns answer a separate question. They count radii where the log response to a synthetic gas quarter-turn has opposite signs under opposite external fields, excluding magnitudes below or equal to 1e-12 dex. DDO 133 high x retains ten of ten in each weighting. Robust high y changes from ten to nine. DDO 168 has zero in all cases. A gas turn changes orientation to the environment as well as to the stars, as shown by the [joint rotation control](../rar_efe_frame_1755923/README.md).

This two-grid static QUMOND experiment does not validate AMR or detect an observed signal. Independent centre and environmental constraints are needed for a predictive test.

[Figure](products/resolution.png) · [Summary](products/summary.csv) · [Rings](products/rings.csv)
