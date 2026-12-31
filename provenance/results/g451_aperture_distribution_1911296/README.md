# Distribution of G451 gas growth at matched elapsed time

Grammar job 1911296 used the same 2,009 fully covered comoving
spheres as the [comparison of the means](../g451_aperture_clock_1911243/).
For each sphere it subtracts the initial gas density ratio from
the evolved ratio. The ratio uses each cosmology's cosmic mean
baryon density. The analysis then subtracts the QUMOND change
from the Lambda CDM change.

At 31.55 Myr after initialization, linear interpolation between
the QUMOND snapshots gives a mean difference of 0.02191 and a
median of 0.01580. The 10th and 90th percentiles are −0.07579 and
0.11995. The difference is positive in 1,191 of 2,009 spheres, or
59.3 per cent. It is positive in 1,189 spheres at both QUMOND
snapshots bracketing the elapsed time. The spheres overlap within
one region selected from the Lambda CDM parent.

The [analysis](../../tools/g451_aperture_clock.py) checks the
coverage, aperture ordering and archived sample means before
interpolating. The [result](distribution.json) records both
bracketing comparisons and the comparison at shared redshift.
The job read compact tables from the completed 1898905 analysis
and verified both input hashes. The source revision was
a1b6045f6532ee4a948f560a0edf6cc7b989719c.
