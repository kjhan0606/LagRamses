# Matching Group 480 initial forces by Lagrangian position

Grammar 1758900 built the CPU diagnostic at c703136f on 9caad937. The full build and executable are under `/gpfs/kjhan/RAR_QUMOND/builds/g480_reader_1758900`. The [builder](job.sbatch) applies the [probe](../../tools/g480_probe.py) to an isolated copy of the [census code](../g480_build_1758718/README.md).

In one-fluid GRAFIC runs without supplied particle IDs, the last real-valued MPI exchange slot is available for integer tags. A tag encodes the parent index in target.xyz and the undisplaced fine cell within that parent. Zero denotes an untracked particle. After exchange, the code associates tags with the usual rank-ordered IDs. The numerical particle IDs are specific to each run. Only the original lattice coordinates identify corresponding material across resolutions.

The [collector](../../tools/g480_probe.inc) samples the CIC acceleration and incoming velocity immediately before the first gravity synchronization kick. It checks the common scale factor and requires one visit per traced site globally. It runs on one OpenMP thread per MPI rank. The stream starts with the initial expansion factor, then 2930 × 64 rows of ten binary64 values each, with x varying fastest inside each parent. Columns give the particle count, fallback CIC count, count on coarser levels, three summed accelerations, summed squared acceleration norm and three summed velocities. Units are internal to lagRamses.

Each row covers one L10 Lagrangian block, with eight L11 or 64 L12 sites. This is a comparison of forces on equal initial mass patches. Neither a fixed Eulerian volume nor a late-time halo shell is implied. Fine-to-coarse CIC fallback and a particle assigned to a coarser grid are distinct diagnostics that can overlap.
