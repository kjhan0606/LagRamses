# Memory allowance for the 64-rank G451 QUMOND restart

The [earlier plan](../g451_z24_1898521/) allowed 4 GiB per rank after the direct restart at redshift 48.982 reached a peak of 2.03 GiB. The older 64-rank experiment on the repacked redshift 58.832 checkpoint reached a higher peak of 4,467,756 KiB (4.26 GiB). [Slurm](rss.psv) recorded a successful MPI step 1895771.0 followed by a failed comparison in job 1895771. The measured memory demand matters even though that run failed the momentum test.

The [planner](../../tools/g451_z24.py) uses the larger of that observation and the projected demand from the native test scaled to the latest parent. With 25 per cent headroom the measured floor requires 5.33 GiB per rank. The planned allocation is now 6 GiB per rank on 64 ranks, or 384 GiB in total. For ΛCDM it remains 8 GiB on 32 ranks. The [test](checks.json) also checked that an interrupted MPI step cannot set the floor. It used the same two example epochs as before.

The [queue record](slurm.psv) shows a single pending controller, 1898584, after 1893177. It supersedes 1898540, which never started and had no descendants. The controller uses revision `69dda6b43556dee478d8a1d4fdb4d74f04c1c6b8`. Its input measurements, timing and storage checks are still required at redshift 29. No production job or dependency through redshift 29 changed.
