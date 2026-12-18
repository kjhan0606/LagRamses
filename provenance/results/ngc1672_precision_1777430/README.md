# Precision forecast across grids

Grammar 1777430 ran revision 371abc99 on the previous 384/192 pilot
inputs. The 45 per-case and per-correlation velocity thresholds agree
exactly with the earlier [1777377 output](../ngc1672_precision_1777377/).
The program now groups results by both geometry and grid. When the
conservative contrast interval contains zero, the reported guaranteed
separation is zero. For an interval entirely below zero it uses the
magnitude of its upper endpoint.

Grammar 1777448 tested overlapping intervals and intervals strictly on
either side of zero, using synthetic replacements in three table rows.
It passed. These synthetic replacements test only interval handling.

Job 1777431 depends on successful completion of 1777358, the continuous
halo analysis of all five spatial grids. It uses the same pinned revision
and performs no new gravitational solves. Grid comparisons remain subject
to the limitations of the fixed-source calculations and their bounds.
See the previous precision report for the observational assumptions and
[the kinematic exposure record](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md).
