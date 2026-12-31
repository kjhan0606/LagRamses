# Spherical overdensity at the G451 gas peaks

Grammar job 1911018 measured the total enclosed mass at both gas
density peaks from the paired G451 output at redshift 48.982113.
For the Lambda CDM distribution the analysis counts particles
at their positions and bounds the contribution of a gas cell
by testing whether the cell lies wholly inside or intersects
each trial sphere. The upper mass at the outer edge of each
radius interval accounts for possible crossings between samples.

Neither gas peak provides a confirmed sphere at 200 times
the critical density. The upper radii are 13.61 proper pc
at the Lambda CDM peak and 10.39 proper pc at the QUMOND peak
coordinates in the Lambda CDM snapshot. The particle count
is zero within either upper radius. The centres are the gas
density maxima in the paired report. The calculation also
reproduces the independent upper bound of 167,250 finest-mass
CDM particles across all possible centres and the
[earlier aperture census](../g451_resolution_1898803/).

Seven numerical tests passed, including a compact periodic
configuration with a known overdensity radius and a crossing
between radial samples. The native snapshot analysis took
105 seconds and used about 1.01 GiB of peak resident memory.

Grammar controller test 1911019 verified the resolution jobs
in the later continuation graph. Job 1911057 waits for the
redshift 39 pair before applying the new analysis. Job 1911058
waits for the paired analysis and mass census before planning
redshift 29. Each later resolution analysis depends on the
matched output for that epoch. Its result does not gate the
next hydrodynamic integration.
