# Tighter multigrid tolerance did not restore replay

Grammar 1760953 at 1ff378f9 failed the relative residual check after both integrations completed. Both namelists differ from the [previous experiment](../g480_checkpoint_1760906/README.md) only in epsilon (0.0001 to 0.000001). Retain the single dump in /gpfs/kjhan/RAR_QUMOND/runs/g480_tight_1760953. The follow-up 1760982 lacked the reference namelist. Grammar 1761003 at bd7beae9 restored that input and verified the original hashes and failed assertion on the existing logs. Its COMPLETE marker covers diagnostics alone.

All five post-checkpoint level 11 relative residuals exceed the requested tolerance in both branches. The first required 11 iterations continuously and 16 on restart. The [replay report](replay.json) gives an unchanged level-count difference and a lower bound of seven particle reassignments. The printed energy statistics also reproduce the earlier comparison. Equal deltas do not identify the same individual particles.

The solver can exit at an absolute residual floor (patch/lagRamses/multigrid_fine_commons.f90 lines 906–920 at 9caad937). Log the active epsilon, both residual norms and the stopping condition before attributing this to the floor. The relative target was not achieved, so this test cannot exclude solver accuracy as a contributor. Retain the restart failure.

The analysis manifest refers to the uncompressed logs. Decompress both run.log.gz files before checking artifacts.sha256. The launch subdirectory contains the simulation provenance.
