# Inclination sensitivity of the DDO 133 speed normalization

Grammar job 1753716 used [revision 39f0c94](https://github.com/kjhan0606/LagRamses/tree/39f0c949868b273c6287545a057ae434dfe51911)
and the [six published uncertainties](../ddo133_errors_1753697/README.md).
The analysis uses the [unblurred model speeds](../ddo133_velocity_1753559/README.md).
No measured velocity enters the calculation.

## Conditional experiment

The reference inclination is 38.9 degrees. We multiply each fixed
speed curve by sin(i) / sin(38.9 degrees). The same factor acts
on every radius of a curve. We leave the noise covariance in
the original units. The angular half widths are sensitivity tests,
not measured inclination errors. The model does not repeat the
deprojection of the source images, change the ring positions,
refit a warped disc, or propagate changes in pressure support.
The published uncertainties may already include geometry errors.
We do not add another random error to the covariance.

The shared case applies the same inclination to both models and
minimizes the separation at the lower edge of the interval.
The independent case compares two possible explanations of the
same galaxy. Each hypothesis can select one inclination within
the same interval. The distance is the minimum whitened length
of the difference of the two scaled velocity vectors. Scaling
both amplitudes down together until one reaches the lower edge
cannot increase the distance. The algorithm checks all four
edges and compares with direct bounded least squares on synthetic
examples.

The [bounds table](products/bounds.csv) reports the number of pairs
with at least 90 per cent optimal recovery under equal priors and
Gaussian errors for a fixed pair. The shared columns use a common
angle. The other columns use independently chosen angles. Recovery
is an ideal pairwise benchmark. The counts carry no probability
weights. The [critical table](products/critical.csv) uses bisection
to locate the independent half width at loss of 90 per cent
recovery. Zero indicates failure at the reference angle. Infinity
denotes right censoring at 10 degrees. The code checks the zero
width against all 36 matching baseline rows.

## Results

Counts reaching 90 per cent among 432 matched pairs per family
on the 62.5 pc mesh with independent ring errors follow.

| Half width (degrees) | NFW shared | NFW independent | DC14 shared | DC14 independent |
| --- | ---: | ---: | ---: | ---: |
| 0 | 234 | 234 | 432 | 432 |
| 1 | 231 | 99 | 432 | 408 |
| 2 | 225 | 5 | 432 | 324 |
| 3 | 217 | 0 | 432 | 288 |
| 5 | 204 | 0 | 430 | 210 |

For independent choices within two degrees the two coarser grids
each retain three NFW and 318 DC14 pairs. At adjacent error
correlations of 0.5 and 0.9 the fine grid retains zero NFW
pairs and 288 and 263 DC14 pairs respectively. The apparent
advantage of absolute speed for NFW depends strongly on how
the geometry is constrained. The next comparison needs an
independent geometric constraint and a consistent deprojection
of light and gas for each trial angle. The counts give no
preference between models for the measured galaxy.
