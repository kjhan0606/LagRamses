# Outward low-acceleration coverage in G451

The L13 analysis now samples proper radii from 0.25 to 20.87 kpc.
Each galaxy supplies its own resolved annuli and stellar frame.
The comparison interpolates over adjacent annuli within a single
source window and uses the acceleration range shared by all
three mass reconstructions. This allows a ΛCDM annulus and a
QUMOND annulus at different physical radii to contribute to the
same part of the RAR.

The workflow saves the first verified projected rotation comparison.
It stops the planned evolution when both profiles support a common
outward-declining interval below the empirical scale
\(g_\dagger=1.20\times10^{-10}\,\mathrm{m\,s^{-2}}\)
at a common projected inclination, or when the sequence reaches
redshift zero. The scale follows
[McGaugh, Lelli and Schombert (2016)](https://doi.org/10.1103/PhysRevLett.117.201101).
Beam-width sensitivity remains available at every measured epoch.

Grammar job [1917124](outer-replay.json) checked the three source
meshes and sky projections on both verified G451 snapshots at
redshift 48.98211. Both snapshots precede stellar birth. The
base and fine grids had proper cell widths of 0.724 and 0.362
kpc. At 20.87 kpc the two profiles sampled 64 and 56 distinct
native leaves. Both carried the flag for subdominant azimuthal
streaming. The job took 6 min 23 s and peaked at 3.63 GiB.
It wrote compact diagnostics from existing snapshots.

The [scheduler fixture](scheduler-fixture.json) checked that the
first projected curve is available when only high accelerations
overlap and the next integration is registered. The low-acceleration
case passed the stop test. The isolated sky projection package and
the restart tests passed with the deployed source.

Grammar planner [1917169](planner.job) waits on the original
L13 simulation jobs 1915476 and 1915477. Resolution registrars
[1917171](z71.job), [1917173](z49.job) and [1917175](z39.job)
keep their L12 dependencies and follow that planner. The older
pending analysis registrations were superseded after all four
new submissions were verified.
