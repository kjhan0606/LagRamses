# Group 480 level 12 initialization and first adaptive step

Grammar 1758889 read the [redshift 49 initial conditions](../g480_l12_1758504/README.md) in 19 min 30 s including the first coarse step and checks. The [effective configuration](effective.nml) used eight MPI ranks, mass-selective refinement at eight particles, FFTW for level 8 and fine multigrid through level 12. The log confirms the FFT direct solve. The maximum fine residual was 9.43 × 10⁻⁵ and the maximum iteration count was 16. The runner checked for unwanted snapshots and backups.

[All 110,480,476 particles](reader.json) passed the initial mass-bin and exchange checks. The 12,001,280 marked sites each had one initial particle. At the first census (a = 0.02216071103), 80,928,529 of 90,665,496 particles of the finest mass were assigned to level 12. The remaining 9,736,967 were on level 11. The level 12 mesh also carried 211,746 particles of the next coarser mass. The level 12 grid count fell from 11,333,187 to 9,839,214. The counts span the box. Radial force convergence and contamination within a formed halo remain open.

This is a one-fluid DMO check. See the [runtime record](run.log) and [reader audit](../../tools/g480_read12.py). The binary stays on Grammar. Verify the retained files with sha256sum -c --ignore-missing artifacts.sha256 inputs.sha256.
