# Group 434 refinement history at a virtual restart

Grammar job 1798451 replayed the level-12 refinement criterion from
[1796115](results/g434_patch_audit_1797421/summary.json) at step 280.
The diagnostic accumulates centre positions across updates. A new
process starts with an empty list. The diagnostic does not serialize
this list in the RAMSES checkpoint.

All 16 rank logs agreed on 18 centres before step 280. No rank selected
another centre during that step. The history came solely from earlier
steps. The independent census at 276 supplied the reference coordinates.
The [test](tools/g434_mask_replay.py) expanded each position by two cells
along each axis and combined the overlapping regions.

The [Fortran fixture](tools/g434_mask_replay.f90) called the compiled
mark_union routine from build 1796094 on 4096 cells with initial flags
set to zero. With no history it marked zero parents. After [restoring
the centres](tools/g434_mask_restore.f90) it marked all 322 expected
parents with no extra or missing coordinates. The archived step also
added 322 flags. Six malformed or mismatched inputs failed the test.
See the [results](results/g434_mask_replay_1798451/summary.json)
and [inputs](results/g434_mask_replay_1798451/inputs.sha256).

This local test does not measure hydrodynamic restart accuracy. Its
centre file represents a virtual split. It has no associated saved
state. Do not use this file to initialize a different step or run.
For a saved split, bind the exact pre-step list, checkpoint digest and
epoch in one verified manifest. Restore the list on every rank before
the first new sample. Compare the first regrid and the transported gas
state with a continuous integration. The existing diagnostic stops at step 284.
No production solver, output schedule or live job changed during the test.
