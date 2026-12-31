# Projected rotation for the G451 L13 pair

After a common output passes the stellar-frame rotation and particle
count criteria, its paired analysis can register one projection job
on Grammar. The projection starts after the native analysis succeeds.
It uses the recorded identities and checksums of the same ΛCDM and
QUMOND snapshots. It writes a compact table and logs, with zero new
simulation dumps and zero backups.

The analysis weights cool gas by its hydrogen mass and samples eight
position angles at each of three inclinations. It reports the
line-of-sight fit at the same proper radii as the native RAR analysis.
The table gives the deprojected speed range and median, numbers of
resolved views and views with the intrinsic rotation sense, and the
range of RAR residual differences where both models have usable
views. The weighting is a proxy for an emission tracer with known
stellar geometry and zero beam width. This diagnostic measures how
projection affects the comparison.

Seventeen unit tests passed. The simulated scheduler advanced through
intermediate and science outputs and registered one projection job
after the paired rotation decision. The job verified both checkpoint
identities before reading them. These tests produced no new
cosmological snapshots.

Grammar registration 1915356 replaces pending registrar 1915303
and pins `c45f8010231504850eb47d20a969d7c323a93710` with controller 1914870
and staged inputs 1914681. The QUMOND first-step job 1914869 began
at 06:02:14 KST on 1 January 2027. At 06:05:48 it was constructing
the initial mesh and had reported the FFTW3 direct solver marker.
The separate paired projection awaits an evolved common output.
