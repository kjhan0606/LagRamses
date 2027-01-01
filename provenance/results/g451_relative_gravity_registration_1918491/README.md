# G451 relative gravity and continuation jobs

Source revision 2f09de6e94d47e195c66291db6eeae4f0dfea2c4 includes the
relative gravitational acceleration at proper separation from the
stellar centre. The analysis adds the signed homogeneous acceleration
to the stored peculiar field and compares the resulting circular
speed with the measured azimuthal streaming speed. The fixed-source
substitutions use peculiar accelerations. The G451 tests passed 95
checks, and the calculation reproduced all 12 rings in the
[archived background comparison](../g451_background_acceleration_20270101).

Grammar rejected simultaneous requests for memory per node and
memory per CPU. The continuation script now requests memory per MPI
rank from the measured resource plan. Grammar accepted the L12 and
L13 shared-placement checks in test-only mode. The restart
uses the parent MPI runtime and the same number of ranks.

The new L13 planner 1918491 waits on native writers 1915476 and
1915477. The new L12 planner 1918485 waits on resolution comparison
1915730. Registrars 1918493, 1918495, 1918497, and 1918499 connect
the two resolutions at redshifts 71, 49, 39, and 29. Registrar
1918501 follows the first stellar RAR at both resolutions.

The replacement table records the submitted arguments, dependency
IDs, and SHA-256 digests. The spooled scripts matched the pinned
files. The active table records the live graph after cancellation of
the nine superseded pending jobs.

At 14:37 KST on 2027 January 1, Slurm projected starts at 23:54
on January 2 for Lambda CDM and 00:26 on January 3 for QUMOND.
The first native output targets z = 84.47 in both models. The prior
calibration in planner 1914870 gives 18.14 and 23.41 hours of runtime
respectively. At those start times the first common epoch would
be available around 23:51 KST on January 3. Both writers were
pending and had yet to create a run directory at the time of the
check.
