# CDM removal and the gravity-law change at fixed G451 gas density

Grammar job 1916958 read the paired G451 snapshots at coarse step
621 and redshift 48.98211. The two snapshots contain no stars or
black holes. The calculation took 130 seconds, used 2.09 GiB at
peak and saved compact force measurements without new snapshots
or backups.

We used the tracer-majority gas peak and the stored gas angular
momentum axis of each model. We sampled 64 azimuths at 1, 2, 4,
and 8 proper kpc. Two periodic cutouts of width 46.32 proper kpc
used cells of width 0.362 and 0.181 proper kpc. A larger cutout
of width 92.65 proper kpc used 0.362 proper kpc cells. The enclosed
gas and particle masses agreed between the two grids of the same
extent. In the Newtonian calculation we combined force components
at each azimuth before taking the radial median. We used the
force relative to the peak for every source.

At the ΛCDM peak, removing CDM reduced the median inward
Newtonian acceleration by 83.7 to 86.7 per cent. Solving QUMOND
on the same gas increased the baryon-only Newtonian magnitude by
a factor of 8.43 to 12.38. The resulting inward magnitudes were
1.26 to 1.86 times the Newtonian values including CDM in the same
cutouts. The Newtonian cutouts with CDM differed from the native
ΛCDM acceleration by −16.4 to +3.8 per cent. The corresponding
force comparisons therefore record the change from native to
cutout gravity separately from CDM removal and the change of the
gravity law.

At the QUMOND peak both native and fixed-source QUMOND medians
were outward. All twelve reference rows from the
[earlier QUMOND cutouts](../g451_ring_env_1916664/) were recovered
with relative differences of at most \(2.3\times10^{-16}\).
The experiment measures changes in the instantaneous gravitational
field while the sources stay fixed. The two gas peaks are independent
sites before stellar birth, so the results describe that pre-stellar
epoch.

The RAR workflow reports the corresponding logarithmic steps at
common proper radii and at equal baryonic acceleration. Each step
uses the same source window on the ΛCDM side. The logarithmic
measurements use positive inward accelerations. The archived
pre-stellar table carries signed accelerations in SI units.
