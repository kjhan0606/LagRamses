# Gravity control in the pilot zoom

Grammar 1782343 compared QUMOND 1776625 with Newtonian baryons 1777551.
The executable, initial files, stellar tables and expansion history agree.
Only use_mond changes in the namelist. Both outputs are at step 8 and
a = 0.01007596192292711. There is no CDM halo in either run.

At each separation take the vector difference of peculiar velocities
between two fixed sites in the central 128³ cube. At 16 cells (1.458 kpc
physical) the RMS is 9.8663 m/s for QUMOND and 9.1380 m/s for Newtonian
baryons. The RMS ratio is 1.0796985. The RMS of the vector difference
between branches is 0.73417 m/s. Subtracting two RMS values gives a
different statistic. The ratio varies by less than 0.000002 across 1,
4 and 16 cells. This weak scale dependence warrants a test for a smooth
velocity gradient. It does not demonstrate a local rotation curve feature.

Relative to initial velocities scaled by a_initial/a_final, the RMS
change of the increments at 16 cells is 9.263 percent for QUMOND and
1.145 percent for Newtonian baryons. The differential response includes
gas evolution. The overlapping pairs are not independent measurements.
These pilot results predate the primordial amplitude and velocity update.

The calibrated first-step audit 1782088 found a maximum relative change
of 2.22e-16 in the reported force RMS after adding a passive mask. This
checks a global statistic only. The control 1782256 follows 1782177 and
analysis 1782344 compares the new pair using the same spatial selection.
