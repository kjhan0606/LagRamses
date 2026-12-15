# DDO 133 third harmonics with uncertain forcing age and halo assignment

Grammar job 1754249 ran [revision c827cf3](https://github.com/kjhan0606/LagRamses/tree/c827cf35e362eb81c5c2f8d24b0a35cda44a5a85).
The [gas boundary experiment](../ddo133_reservoir_1754222/README.md)
defines the prescribed fields, initial gas profiles and reservoir.
This test uses the 64–210 arcsec annulus with 1 arcsec gas spacing,
128 azimuths and 62.5 pc gravity cells. The mass map, stellar
normalization, pattern speed, drag and orientation are fixed.
The two log density smoothing widths and both radial boundary
prescriptions yield four gas histories for each of QUMOND and 18
spherical halos. NFW and DC14 each use nine assigned stellar mass
and concentration offset pairs. These static halo prescriptions
omit the live response of a cosmological galaxy.

The [audit](products/audit.csv) indexes each prediction by model,
offsets, gas choices and elapsed time. The [ring table](products/rings.csv)
gives the complex intrinsic third harmonic in km/s for each prediction.
Every history uses 72 steps per 10 Myr. The [time step check](products/steps.csv)
compares the DC14 reference contrast to the earlier 60-step result.
No observed velocity data enter the analysis.

## Comparison

Each [nearest pair](products/nearest.csv) links source and alternative
indices in the audit. Q rows take QUMOND as the source. H rows reverse
that direction. The [summary](products/summary.csv) groups by source
time. Matched comparisons share age, smoothing and boundaries.
Age_free allows the alternative to select any of twelve 10 Myr samples
but retains common gas choices. All_free also allows alternative
smoothing and boundaries. Halo offsets vary in every test. The
minimum at each Q source time selects the hardest of four gas cases.
No probabilities are assigned to these choices.

The distance is the Euclidean norm of the complex difference across
six radii. Detrending projects out the constant and log radius terms
from the real and imaginary parts separately. That removes smooth
trends and can also suppress real gravitational information. The
projection tests how much separation survives in radial structure.

## Ideal precision benchmark

For two fixed mean vectors and independent Gaussian errors of common
standard deviation σ per real or imaginary coefficient, the midpoint
decision rule has equal error probability Φ(−d/(2σ)) for both templates.
The same expression applies within the orthonormal retained subspace
after projection. The sigma90 column reports d divided by twice the
90th standard normal percentile. A larger σ precludes simultaneous
90% correct decisions even for that pair using the selected statistic.
A smaller σ gives no such guarantee for a composite family. Beam
transfer, correlated errors and other parameters are absent. The
sampled minimum can exceed the continuous minimum. A forcing age
near zero would erase the contrast by construction.

## Results

The largest change in the reference contrast on increasing the
number of steps was 2.08e-5 km/s. The following distances are
minima over the four QUMOND gas choices and both halo families.
The alternative can choose its age and gas settings independently
in the free columns. Units are km/s.

| QUMOND age (Myr) | Full matched | Full free | Detrended matched | Detrended free | Detrended free σ90 |
|---:|---:|---:|---:|---:|---:|
| 60 | 2.318 | 1.963 | 0.307 | 0.252 | 0.098 |
| 80 | 2.299 | 2.154 | 0.442 | 0.435 | 0.170 |
| 120 | 1.610 | 1.605 | 0.219 | 0.174 | 0.068 |

The largest free minimum among the sampled QUMOND ages occurs at
80 Myr for both statistics. The full minimum pairs indices 7 and
574 (DC14 at 110 Myr). The detrended minimum pairs 43 and 284
(NFW at 90 Myr). The latter pair shares a 16.5 arcsec kernel and
reservoirs. Different pairs attain these minima, so the ratio of
the two columns cannot measure the fraction of power in bends
for an individual galaxy. Across all ages the smallest detrended
distance is 0.069 km/s at 10 Myr.

At 60 Myr allowing the alternative age alone reduces the detrended
minimum from 0.307 to 0.258 km/s. Freeing the other gas settings
reduces it further to 0.252 km/s. Most of the separation in this
experiment depends on retaining broad radial trends. There is no
independent age measurement to select 80 Myr. These conditional
precision requirements give no observational preference for a law.
