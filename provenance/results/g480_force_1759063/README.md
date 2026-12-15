# Initial L11 acceleration on matched Group 480 mass patches

The MPI step in Grammar 1758966 completed with [the revised probe](../g480_build_1758964/README.md) at an initial expansion factor of 0.019999999553. The original batch failed during analysis because it compared the second grid counts with the [time-limited evolution](../g480_evolve_1758757/README.md). That evolution used a different step length. Its dependent job 1758980 was cancelled. No simulation rerun was needed.

Grammar 1759063 at b7e6f60e [rechecked](check.sbatch) the original run against [the adaptive reader](../g480_reader_1758652/README.md) with a byte-identical namelist. Both sets of four grid counts, the phase-space signatures, initial counts by mass and rank, maximum multigrid iterations and maximum residual agree. The original files remain in `/gpfs/kjhan/RAR_QUMOND/runs/g480_force_l11_1758966`. [Source hashes](source.sha256) identify the inputs to this reanalysis. The manifest refers to forces.bin and the uncompressed [log](run.log.gz).

All 1,500,160 traced sites were counted exactly once at initial gravity synchronization. No traced site used a coarser grid or a fallback cloud-in-cell stencil. This applies to the traced sites at the first force evaluation. Later times and the larger buffered population require separate checks.

The [velocity check](reader.json) compares the pre-kick vectors on 187,520 L10 blocks with independent averages of GRAFIC velocity components. One fitted unit factor across all components was 7.99999987 × 10⁻⁶ with fractional RMS residual 8.71 × 10⁻⁹. This tests spatial correspondence after MPI exchange. It cannot calibrate the absolute velocity normalization. [Regional force statistics](regions.csv) use internal code units.
