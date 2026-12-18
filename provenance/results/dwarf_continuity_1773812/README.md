# Third checkpoint of the dwarf parent

Grammar 1773532 requested the third runtime output from 1756863.
The file closed at step 1374, a = 0.54159430467 and z = 0.84640.
Grammar 1773812 verified both inventories and hashes for outputs 2
and 3. All 134,217,728 IDs occur once per file, with equal masses,
periodic positions and finite velocities. The same 131,072 particle
IDs as in the [first comparison](../dwarf_continuity_1773806) gave a
median drift residual of 0.04793 base cells. Shuffling gave 246.93.
The third HDF5 file occupies 25,020,988,168 bytes.

## Recovery from insufficient initial capacity

In test 1773516 the patched 32-to-24 reader used the full Hilbert
extent on checkpoint 2. It then exhausted free grids on 15 ranks
at level 11. We cancelled the stalled test and Slurm cancelled its
dependent jobs 1773538 through 1773545. The original run continued.

At source fd43ea8e, read_params.jaehyun.f90 divides the totals by
the MPI size only if the per-rank counts are zero. The checkpoint
reader stops at an empty free list during grid insertion. Revision
3d7c2137 explicitly allocates 3.2 million grids and 8 million particles
per rank. The 24-rank totals are 76.8 million and 192 million.
The restart test and continuation use the same capacities.

The following submissions supersede the [earlier chain](../dwarf_restore_build_1773515/recovery.md).
These are dependencies, not completed results.

| Job | Required result |
|---|---|
| 1773888 | After 1773812, restore checkpoint 3 and compare step 1375 with the original run. |
| 1773893 | After a successful 1773888 and termination of 1756863, require TIMEOUT and the same latest checkpoint before advancing. |
| 1773894 | After 1773893, build the z=0 catalogue. |
| 1773895 and 1773896 | After 1773894, trace particles and measure cross-resolution overlap. |
| 1773897 | Check pairs after both tracing and overlap. |
| 1773898 and 1773899 | Measure zoom regions and aperture sensitivity after tracing. |
