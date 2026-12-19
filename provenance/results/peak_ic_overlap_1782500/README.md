# Gas in the registered zoom at z = 99

Grammar 1782500 reads QUMOND job 1782177 and the calibrated LCDM inputs
from 1781289 selected by the 1782345 launcher. The baryon-only branch
uses GR seed transfers before switching to QUMOND. Both branches share
the random realization and target coordinates. Their gas fields differ.

The cube spans two parent cells (781.25 comoving kpc/h) about l_PP at
128.5 parent cells on each axis. We verified both masks throughout the
cube and a one-cell margin. Each row averages disjoint blocks. Convergence
means minus the divergence of the peculiar velocity in comoving coordinates,
computed by a centered difference. It omits density weighting. Header
spacings are in Mpc, as the registration code specifies. An initial
analysis (1782498) stopped because its check expected Mpc/h.

| Side in comoving kpc/h | Blocks | Upper decile size | Shared density | Shared convergence | Density correlation | Convergence correlation |
|---:|---:|---:|---:|---:|---:|---:|
|24.41|32768|3277|111|111|−0.287|−0.292|
|48.83|4096|410|11|11|−0.345|−0.347|
|97.66|512|51|1|1|−0.430|−0.431|
|195.31|64|6|0|0|−0.554|−0.555|

The counts at L14 compare models separately for each variable. Equal
counts do not imply identical block IDs across variables. At 24.41 kpc/h
the L13 and L14 density rankings select the same 3277 blocks within each
model. For convergence the resolutions share 3275 in QUMOND and 3094 in
LCDM. MUSIC levels are nested and correlated. This comparison tests
sensitivity to averaging and differencing, not independent realizations.
The JSON rms_ratio is the ratio of centered standard deviations, Q over
LCDM for model comparisons and L14 over L13 for resolution comparisons.

These are relative ranks inside one selected region. Top ranks need not
mean positive overdensity or collapse. Spatial correlations preclude a
binomial significance estimate. Track descendants separately and require
measured mass overlap before identifying a common galaxy. A difference in
the evolved pair includes different initial gas fields and backgrounds.
Use fixed baryon inputs for a gravity-only comparison.
