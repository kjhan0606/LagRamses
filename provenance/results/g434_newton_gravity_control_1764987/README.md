# Group 434 matched Newtonian baryon and QUMOND evolution

Grammar job 1764987 completed in 35 minutes and 23 seconds with
exit code 0:0. The archived manifests were checked in the original
run directory. The [QUMOND reference job
1764143](../qumond_g434_adaptive_1764143_1764313/1764143)
uses the same executable, baryon initial inputs, background, MPI
layout, synchronized step size and adaptive refinement rule.
The effective namelists differ in the gravity switch and the
output frequency. The Newtonian control wrote no new snapshots
or backups. Runtime logs identify the Newtonian composite mode,
with no second, phantom-density solve, and all force residuals
pass the tolerance of \(10^{-9}\).

Both runs advance four steps from \(z=99\) to \(z\simeq98.24611\)
on 72,006,460 leaves. The runs produce no stars, sinks or
refinement changes during this interval. The ratio of
volume-weighted RMS accelerations, QUMOND divided by Newtonian,
is 33.96267 before the first gas step and 34.11565 at the common
endpoint. Relative to the initial force of each run the RMS
increases by 1.97289 per cent in QUMOND and 1.51563 per cent
in the Newtonian control. The final integral of gas energy
stored in the hydro state is 0.53753 per cent larger in
QUMOND. The log summary gives total gas energy and does not
separately resolve a difference in internal energy at this
precision.

This is a force-law control on the same prescribed baryonic
realization and expansion history. The Newtonian arm has no CDM
and does not represent the ΛCDM zoom. The tested interval
precedes galaxy formation.
