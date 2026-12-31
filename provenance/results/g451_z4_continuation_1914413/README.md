# G451 continuation to redshift four

We selected redshift 4 as a follow-up epoch using the
[collisionless progenitor measurements](../g451_parent_mass_budget_1914351/).
The existing sequence analyses the common output at redshift 7.
The new controller first checks the stellar associations, gas
rotation, and the enclosed ΛCDM particle count at that output.
When the pair still needs further evolution, the controller uses
the measured rates and memory to decide whether both models fit a
continuation to redshift 4.

Both restarts preserve the native MPI domains and use one common
output at a = 0.2 and zero backups. The parser and dispatch checks
passed for the ΛCDM checkpoint sequence and the QUMOND sequence
with an additional earlier output. The redshift-4 pair uses the
redshift-7 analyses as its parent record and schedules stellar
kinematics, RAR, and resolution measurements after both runs pass.

Grammar controller 1914413 uses revision
1b1ecfcc31a6a7e1d0810773ebe345b27ff2652c and waits for successful
completion of the regression replay 1914389 and the ΛCDM
redshift-39 run 1913267. The controller reads the same verified
QUMOND redshift-39 output and reuses the existing QUMOND
redshift-29 continuation. The previous controller 1913619 is held
as a fallback during verification. The [deployment record](deployment.txt)
lists the live jobs and their prerequisites.
