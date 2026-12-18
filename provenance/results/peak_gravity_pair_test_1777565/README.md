# Common-aperture pair test

Grammar 1777565 ran the committed pair code 37e5d58e on small synthetic
tables. The Newtonian/QUMOND, LCDM/QUMOND early-epoch, and LCDM/QUMOND
parent-epoch branches all selected common apertures, preserved the model
labels, and recovered log10(2) for a positive factor-of-two force ratio.
The synthetic test checks the table interface, not the field solver.

Grammar 1777551 is a baryon-only Newtonian control chained after the
QUMOND L14 startup 1776625. Jobs 1777563 and 1777564 read the resulting
snapshot and compare common apertures with QUMOND job 1776906. The control
uses the same initial fields, background, physics configuration and step
cap as the QUMOND startup. A preflight rejects differences in the effective
namelist other than use_mond. The comparison is conditional on all jobs
completing and their runtime audits passing. A Newtonian baryon-only
control is not the LCDM prediction.
