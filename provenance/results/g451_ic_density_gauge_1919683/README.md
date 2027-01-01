# Density gauges for the G451 initial conditions at redshift 99

The G451 L13 zooms use the GR density transfer in synchronous gauge
and the baryon velocity transfer in Newtonian gauge. We checked all
5,334 rows of the QUMOND MUSIC input against the archived CAMB output.
The baryon density and velocity columns agree exactly. The MUSIC log
gives \(aH/h\) velocity conversions of 561.248552588 and 241.915681768
\(\mathrm{km\,s^{-1}}/(h^{-1}\,\mathrm{Mpc})\) for ΛCDM and QUMOND,
respectively. The [L13 initial conditions](../g451_l13_ic_pair_1912083/)
keep these original transfers and conversions.

The auxiliary Newtonian CDM velocity column in CAMB specifies the time
shift from the synchronous gauge, including for the zero-CDM GR
calculation. The baryon-only MUSIC table omits this auxiliary column.
The audit reproduces the archived CAMB calculation with the auxiliary
column and verifies the original baryon columns before using it. The
audit converts baryon density and measures changes in density variance
and in the signed covariance with Newtonian baryon velocity convergence.
The Fourier sums use the parent and level-13 periodic lattices before
nested-grid assignment. The same calculation was previously made for
the [redshift-49 parent](../qumond_gr_transfer_sampling_1272228/README.md).
[Density transformation](https://arxiv.org/abs/astro-ph/9506072) and
[CAMB transfer conventions](https://camb.readthedocs.io/en/latest/transfer_variables.html).

Grammar job 1919683 pins `0b2faa8bd8ba251330ccfbfd10055c388429dab6` and
requests four CPUs, 8 GiB and up to two hours. The analysis writes
compact transfer tables and logs. The simulation output and backup
counts are both zero. Nine local tests passed and the scheduler
accepted the [submission](live.psv). The job was waiting for priority
at registration.
