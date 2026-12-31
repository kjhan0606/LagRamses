# G451 checkpoint validation at redshift 39

Grammar job 1910324 completed at 00:13:54 KST on 2027-01-01. Its verified
QUMOND checkpoint has a = 0.025 at step 779, with 48,640,530 AMR leaves and no
stellar particles, stellar births, or sinks. The largest density of the
evolved hydrogen field in the tagged gas is 0.01224 cm^-3. At the preceding
matched checkpoint, redshift 48.98211, QUMOND and Lambda CDM also had no stars
or sinks. The QUMOND tagged-gas maximum then was 0.02399 cm^-3. The density
values use the evolved hydrogen field. The star-formation routine tests
total gas density with a fixed hydrogen mass fraction.

Lambda CDM job 1804895 wrote a redshift 39 dump at step 1020. The MPI task
exited normally, but the batch exited with code 1. The validation at
lines 113–115 of `provenance/tools/g451_resume.sbatch` at
`0f94734c98e34b804c43d216366280fd8039a6d2` rejected all warnings from the
Godunov update and AMR synchronization check. The eight rank logs contain
1,178 reports of negative internal energy, with a minimum of
-1.945e-14 in code units. All reports came from level 8. The sum of the
reported counts is 6,922 cell visits, including any repeat visits. The
Lambda CDM dump is restricted to diagnostics. Redshift 48.98211 remains the
last verified common output.

Job 1912925 restarts Lambda CDM at step 772 from the verified common epoch.
It uses the local Lax–Friedrichs flux and sound-speed-limited slopes, which
were also used for the accepted QUMOND integration to redshift 39. The
two-update Lambda CDM test in job 1910379 verified the restart and a maximum
relative gas mass error of 3.85e-14. The paired gas diagnostics 1912933 and
1912934 wait for the rerun. Job 1912983 separately measures gas kinematics
in the verified QUMOND output. The independent L13 initial-condition
generation job 1912083 started at 00:14:08 KST.

`observation.json` records the accepted QUMOND summary, the rejected
Lambda CDM rank-log counts, and Slurm accounting at 00:35 KST. The
checkpoint manifest was produced by the completed QUMOND batch.
