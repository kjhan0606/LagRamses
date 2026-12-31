# Verification of the recovered G451 continuation

Grammar job 1910056 passed on 31 December 2026 with exit code 0. It read the real G451 checkpoint at step 621, checked the 16-rank writer, and regenerated the same redshift 39 namelist used by the failed integration. That comparison fixes the gas physics, expansion, and single-output schedule before the 64-rank restart.

The remainder of the [test](test.json) uses small example HDF5 files and Slurm accounting from earlier runs. The code rejected a recovered QUMOND header with the wrong writer rank and verified the next two decks. The example ΛCDM path changes from 8 to 32 ranks. The example QUMOND path reads a 64-rank file on the same 64-rank domain layout. Both request the same scale factor at redshift 29. The test checked that subsequent hydro and diagnostic arguments reference the preceding jobs and the matching input decks. It did not call Slurm to launch a child simulation.

Jobs 1910039 and 1910046 stopped before these checks because auxiliary Python files were missing from their isolated directories. The revised script stages those files. See the [live recovery record](../../g451_q64_recovery_20261231.md) for the production IDs and status.
