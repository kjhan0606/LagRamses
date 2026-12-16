# Group 434 QUMOND at a common epoch with two timestep sizes

Grammar jobs 1763769 and 1763770 resume checkpoint 1763642 on the
same 72,006,460-leaf fixed geometry. The first computes one step
of 0.085 in supercomoving time. The second computes two steps of
0.0425. Both end at redshift approximately 98.789 with the same
source options. Gas mass and RMS acceleration agree initially
at the precision of the recorded restart receipts.

The final RMS accelerations differ by 5.51e-8 relative to the
finer result and by 1.16e-5 relative to the growth in RMS
acceleration over the interval. The total gas energy differs
by 4.04e-6 and the reported gas masses agree to approximately
1e-14. The two Poisson relative residuals stay below 1e-9.
The short test measures integral quantities on the early
fixed mesh. Later adaptive runs must still respect the local
hydrodynamic, gravity, and particle timestep limits.

Both runs read the existing checkpoint and wrote no new snapshots.
