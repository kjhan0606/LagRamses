# Compact level-14 zoom at the first step

Grammar 1775941 compared 1775939 (QUMOND) with 1775940 (Newtonian gas).
It checked the executable, 63 initial fields, stellar tables, site
registration and namelists. Only use_mond differed between the two
namelists. The solver used 16 ranks for each run. No snapshots or
backups were written. The stored solver logs preserve their original
spacing to match the SHA256 manifests.

Both runs evolved 47,607,589 leaves from a = 0.01 to
0.01000222816632185 in one step. They formed no stars or sinks and
did not regrid. The reported relative residuals were below 1e-9.
The ratio of volume-weighted RMS acceleration changed from 9.17148379
to 9.17247128. The QUMOND gas energy was 0.30183 percent higher.
The recorded final gas masses were equal.

The wide L13 test in 1775934 gives almost the same global force ratio.
The two masks and higher-level perturbations differ. Agreement in
the volume average does not measure local convergence at the target.
The LCDM first step ended at a different scale factor in 1775793.

QUMOND required 626 and 613 iterations at initialization and 246
and 249 in the next field evaluation. The solver timer reports
2363 seconds in Poisson out of 3399 total. The 16-rank single step
took 57m41s including setup and verification. A production estimate
must separate startup and subsequent solves. The run used the
archived executable and cannot validate later changes to periodic
source centring or MPI flux accumulation.
