# Measured ΛCDM startup and the G451 L13 continuation to redshift 39

ΛCDM job 1914693 completed at 05:10:28 KST on 2027-01-01.
It verified 275,124,942 initial AMR leaves and the predicted CDM
inventory. The [first-step inventory](lcdm-first.json) gives a relative
baryon-mass change of 6.38e-15 and zero stellar and sink records at the
end of that step. The MPI step took 1,407 seconds and peaked at
9.787 GiB per rank. RAMSES reported 779.98 seconds of startup and
382.82 seconds for the coarse update.

The staged estimator uses the archived G451 ΛCDM reference to forecast
175 coarse updates and 18.14 hours of allocated computation for the
first common epoch at a = 0.011699877790578912. The calculated request
is 28 hours with one HDF5 output of about 85.5 GiB and zero backups.
The memory check uses 25 GiB per rank. This is a single-branch estimate.
QUMOND job 1914869 must pass its first step before controller 1914870
sizes the two matched runs.

Registration job 1914971 replaced pending job 1914871 on Grammar.
It depends on the same controller 1914870. It uses revision
08f2e8a011f8fa1041e5b344777b2ec8078b4a87. This revision adds a paired
step from the verified redshift-49 reference to a = 0.025.
It uses the measured redshift-71 to redshift-49 interval to check
wall time, step count, memory and disk space. It schedules one
matched restart dump per branch and zero backups. Its analysis checks
the full ancestry of each checkpoint, counts stellar associations and
measures gas streaming in a consistent set of proper-radius rings.

The regression suite exercised both restart branches and the gas
rotation criteria. A scheduler fixture checked the three successive
native HDF5 restarts, the dependencies on both writers, and the
archive checks for the redshift-49 and redshift-39 analyses.
At registration, the redshift-39 hydro work awaited the earlier
matched outputs.
