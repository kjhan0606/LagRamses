# Early matched zoom comparison

Grammar 1776876 exercises the comparison code on constructed input
tables. The test covers partial overlap, a change in ordering, signed
differences, duplicate keys and inconsistent epochs or cell sizes.

The planned comparison uses a = 0.01007596192292711, predicted from
the eighth step of the uniform QUMOND parent (1774530). The LCDM run
1776871 checks the actual QUMOND zoom output (1776625) against this
prediction before evolving. The registered namelist uses the same
minmod limiter and a single scheduled output. It allows L15 refinement
in LCDM. The QUMOND zoom stops refinement at L14.

Jobs 1776872 and 1776854 measure the LCDM and QUMOND gas velocities.
Job 1776873 joins only locations with coverage at L14 or finer in both
runs. The grid contains 343 positions with aperture radii of 8 and 16
L14 cells. These positions overlap and do not count as independent
galaxies. Rates use each model's own expansion, and physical rates
are also recorded. The models have different initial transfers and
elapsed proper times. This comparison is an early hydro check.
