# Separate IC mass resolution and mesh depth for Group 480

Grammar 1760805 built source 9caad937 with [diagnostic changes](../../tools/g480_deep_patch.py) at 60bbacf9. Infer the highest initial level from contiguous GRAFIC paths. Retain mass columns L8 through L12 and allow grid rows through L18. The production gravity solver and refinement law are unchanged. The executable remains in /gpfs/kjhan/RAR_QUMOND/builds/g480_reader_1760805.

[Grammar 1760844](test/COMPLETE) at 74096751 ran the [synthetic census](../../tools/g480_growth.py) with the original L11 mass counts. At step k the fixture puts k L11 particles on L17 and retains all remaining particles on their original levels. The test checks all 64 counts above the IC level and rejects a missing row, duplicate row, dropped particle and nonzero error flag. It verifies the parser and bookkeeping. These constructed counts do not describe actual mesh occupancy.

The [64-step configuration](test/proposed.nml) differs from /gpfs/kjhan/RAR_QUMOND/runs/g480_deep_1760820/effective.nml only in nstepmax. Grammar 1760858 requires 1760820 to pass before starting from the same z = 49 ICs. It checks the same executable and first two censuses. The launch path is /gpfs/kjhan/RAR_QUMOND/runs/g480_growth_1760858/effective.nml. No snapshots or backups are scheduled. This is an early one-fluid DMO run. The L17 ceiling does not establish the spatial resolution of a formed halo.

Check retained build files with `sha256sum -c --ignore-missing artifacts.sha256` and the test files with `sha256sum -c artifacts.sha256` in test.
