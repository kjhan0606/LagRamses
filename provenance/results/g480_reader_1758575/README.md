# Group 480 L11 one-fluid reader and first step

Grammar 1758575 ran 39c95d5d with the [isolated reader](../g480_build_1758572/README.md) and [z49 inputs](../g480_ic_1758457/README.md). The eight-rank run took 142 s with a Slurm maximum resident set of 1,685,300 KiB for the largest task. The [effective configuration](effective.nml) suppresses snapshots and backups. None were written.

All 1,500,160 sites in the five-radius trace occurred exactly once before displacement. The [separate displacement test](../g480_displaced_1758599/README.md) checks CIC coverage against the raw mask. The reader counted 30,465,513 particles across the box. Exact counts in mass bins of 8⁻ᴸ code units agreed with the initial leaf counts at each level. They summed to unit mass both before and after redistribution. Both order-independent signatures of position, velocity and mass matched.

| Level | Initial particles |
|---|---:|
| 8 | 16,717,862 |
| 9 | 194,111 |
| 10 | 630,372 |
| 11 | 12,923,168 |

The base FFTW solver completed and the fine solver used at most four iterations with maximum reported error 9.123 × 10⁻⁵ at a tolerance of 10⁻⁴. This residual does not measure force accuracy. The fixed-map setting preserved refined cells but the number of L11 grids increased from 1,615,396 to 1,888,179 by the second mesh report. Reassess expansion and refinement before longer integrations. The high-resolution particle count covers the full initial region. Neither halo membership nor convergence at the observed radii has been measured.

[Diagnostics](reader.json) · [Run log](run.log.gz) · [Input hashes](inputs.sha256) · [Full artifact hashes](artifacts.sha256). The log hash refers to the uncompressed file.
