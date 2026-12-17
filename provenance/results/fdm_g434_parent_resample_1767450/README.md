# Wave-resolved Group 434 parent on the L9 lattice

Grammar job 1767450 generated the eight gas and FDM density and velocity GRAFIC fields at 512 cubed. The interpolation uses only the signed Fourier modes of the validated 256 cubed parent at z=99. The new sampling includes the exact cell-centre translation and introduces no additional white-noise modes. The finite positive density tests and signed field replay passed after float32 storage. The earlier phase-resolution result 1767435 establishes the initial wave-velocity accuracy on the new grid.

The output is a fixed periodic 25 Mpc/h parent. The files are retained in `/gpfs/kjhan/RAR_QUMOND/initial_conditions/fdm_g434_parent_resample_1767450`. The run uses no RAMSES steps or snapshots and writes no particle positions. A native all-wave FDM initialization and short evolution gate is required before releasing a cosmological parent evolution.
