# G451 validation after a change of MPI ranks

The [native reader](../../../patch/lagRamses/restore_hdf5.f90) already repartitions the two G451 checkpoints. The [continuation check](../../tools/zoom_resume.py) still required the message that indicates unchanged Hilbert domains. Grammar job 1897830 verified a correction using the original HDF5 files and logs from the [listed jobs](slurm.psv). It performed no new integration. The [results](comparison.json) cover the first replayed update or the force at an output boundary.

| Parent and restart | MPI ranks | Relative change in gas mass | Relative change in tagged mass |
| --- | ---: | ---: | ---: |
| ΛCDM step 572, 1897531 | 8 → 8 | 0 | 0 |
| ΛCDM step 572, [1897120](../g451_direct_1897120/) | 8 → 32 | +7.66 × 10⁻¹⁴ | +1.39 × 10⁻¹³ |
| QUMOND step 621, 1897269 | 16 → 16 | 0 | 0 |
| QUMOND step 621, [1897270](../g451_q4_64_1897270/) | 16 → 64 | −9.99 × 10⁻¹⁵ | +2.00 × 10⁻¹⁴ |

For a new layout, use `compare MODEL PARENT CHECKPOINT --reader-ranks N` from the run directory. The checker reads the writer count in the HDF5 header, checks the log for the requested model and both counts, and requires rebuilt Hilbert bounds and load balancing. It requires particle exchange when the input contains particles. Omitting the option continues to require the original layout. The [tests](../../tools/test_g451_rank_overlap.py) also reproduced the existing fixed-epoch QUMOND result for job 1804858 on two ranks. All eleven negative controls failed as intended.

A periodic QUMOND dump can overlap a complete gas update. In this case the ordinary comparison failed on all three components of the nearly cancelling net momentum. The optional [high-precision comparison](../../tools/zoom_rank_replay.py) for a gas-only replay takes `--wide-reference DIR` after verifying the reference files. Both runs must share the input snapshot, executable, namelist and physical switches. The same-layout reference must first pass the ordinary check against the parent. Each of the 19 integrals must then agree across layouts at the existing relative and absolute tolerances of 10⁻⁷ and 10⁻²⁵. The extra check limits the norm of each discrepancy between ordinary and independently summed momentum to 10⁻¹² of √(2ME), with gas mass M and gas energy E in code units. The largest momentum discrepancy between layouts at this step fell from 1.15 × 10⁻¹⁸ to 7.55 × 10⁻²⁵. The [four-step comparison](../g451_q4_check_1897349/) also measured velocity and acceleration at every leaf.

The [initial failure](../g451_rank_changes_1896170/) involved the stellar source record. A separate offline file conversion changed negative sink cloud IDs. The [visit audit](../g451_visit_diff_1897017/) traced a later discrepancy to repeated list visits, while the [header audit](../g451_live_audit_1897478/) found an uninitialised dark matter count. The native tests above read unmodified checkpoints. The ΛCDM 32-rank sample covers one update with the original direct reader. Job 1897532 will use the corrected header writer path for the longer comparison. These checks leave the queued production jobs unchanged.

Verify the compact records here with `sha256sum --strict -c grammar.sha256`. The pinned inputs refer to the original Grammar paths. The [Slurm script](job.sbatch) checks those digests before reading any measurements.
