# Paper I. Shape information with unknown ring correlations

Grammar jobs 1759449 and 1759476 used only previously examined data. The comparison of the DDO 52 bend with the published speeds remains the original prospective measurement. The tests of the endpoint ratio and the full three-ring shape are retrospective. No new velocities were opened.

## Model separation at the least favourable correlations

For fixed log acceleration contrast weights w, the largest noise standard deviation allowed by the marginal errors s is the sum of |w_i|s_i. A shared noise variable with the appropriate sign on each ring attains the maximum. Each contrast may have a different least favourable correlation matrix. The separation is the absolute difference of the predicted contrasts divided by the largest noise standard deviation. The results compare individual contrasts under worst-case errors. The comparison gives no ordering at every common covariance.

The first and last sampled rings remain fixed over the halo parameter domain. The lower bounds on the endpoint separation are 0.477 for NGC 7793 and 6.489 or 1.868 for DDO 154 with the rotation or circular speed errors. The upper bounds for all linear contrasts cancelling a quadratic in log radius are 0.093, 2.605 and 0.418. A vertex of the unit weighted absolute-sum ball with three moment constraints needs at most four nonzero weights. We enumerate the 495 or 35 possible quadruples. Opposite corners bound each log acceleration in each of 256 by 256 halo cells. A coarser grid checks nesting. Linear programming checks the independent polynomial fit at three points for each calibration. The bounds cover the NFW family, prescribed disc settings and fixed measurement errors in the paper.

## DDO 52

The two shape coordinates are the bend in log acceleration and the log ratio of the outer and inner speeds. A common multiplicative speed scale cancels in both. Transforming the eight corners of the three speed intervals gives a hexagon. The nominal full-ring QUMOND model has a speed ratio of 1.959. The published intervals allow 1.298 to 1.797. The nominal NFW model has a ratio of 1.402. The common speed interval test uses all three rings. The smallest common enlargement of the marginal error widths gives 1.530 for QUMOND and 0.530 for the nominal halo. The two input data reductions share a galaxy and the fixed-angle reconstruction has no independent errors. The intervals carry no joint coverage probability.

The 60 full-ring calculations cover two H I weightings and three grid spacings. Each configuration has one QUMOND prediction and nine sampled NFW haloes. Eight additional rows use opposite major-axis sectors for the two nominal predictions at the original resolution. The two-dimensional hull check agrees with the speed interval test for all 68 rows. The baryon maps, distance, vertical profiles and pressure correction remain conditional inputs.

## Reproduction

Run `sha256sum -c inputs.sha256 -c artifacts.sha256` at the archive root and again under `shape`. The nested input manifests refer to the original experiments. Only files used for the new analysis are included.

In an empty working directory, set `archive` to the absolute archive path. Run the following commands on an allocated CPU with NumPy, SciPy and Matplotlib.

```bash
(cd "$archive/provenance/tools" && python3 -B -m unittest -v test_rar_marginal)
python3 -B "$archive/provenance/tools/rar_marginal.py"
python3 -B "$archive/shape/ddo52_shape.py"
```

The main numerical results are in `report.json`. The file `pairs.csv` identifies the signs and bounds for every pair. The files `ddo52.csv` and `polygon.json` contain the three speeds and two projected coordinates for every DDO 52 comparison. The plotted symbols use the natural H I map and the original 256 cubed prediction.
