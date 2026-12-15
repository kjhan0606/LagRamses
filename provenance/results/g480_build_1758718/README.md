# Group 480 active-list census build

Grammar 1758718 compiled the [isolated CPU build](job.sbatch) with the census option at 678bfd1e using base revision 9caad937. The source tree, executable and full log are in `/gpfs/kjhan/RAR_QUMOND/builds/g480_reader_1758718`. The [hash list](artifacts.sha256) includes the instrumented sources. The initial particle reader matches the [earlier build](../g480_build_1758572/README.md).

The [diagnostic](../../tools/g480_census.inc) visits the active particle lists on every mesh level at the first update_time call of each coarse step. It counts each original mass bin on its current mesh level before the upward merge. The reduction rejects invalid indices, repeated local particle slots, nonpositive identities, nonfinite coordinates or velocities, and masses outside the expected bins. It does not test global uniqueness of particle identities. Counts include the full box. They cannot locate interlopers in the evolving halo.
