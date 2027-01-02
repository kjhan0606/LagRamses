# G451 at redshift 39 after mesh refinement

[Grammar job 1921579](account.psv) finished in 28 min 03 s. The run
read the original G451 checkpoint from job 1910324 on 64 MPI ranks
and advanced steps 779 to 781 four times. The control and trial used
the solver from 1916390, which includes changes to cooling and stellar
births. Only the initial estimate for the two potentials changed.
The [comparison](comparison.json) verified the order of mesh updates,
the physical times, CPU placement and sample coordinates. The checkpoint
was unchanged. The runs produced no snapshots or backups.

| Execution order | Control, s per step | Trial, s per step | Reduction | Total seconds for control and trial |
| --- | ---: | ---: | ---: | ---: |
| Control then trial | 123.510 | 88.715 | 28.2% | 457.774 and 367.739 |
| Trial then control | 121.430 | 89.340 | 26.4% | 453.753 and 368.486 |

Each step time averages the two steps after the initial update. Each
total includes the restart. The trial needed 184 iterations per run
and the control needed 263. The largest relative residual was
9.63 × 10⁻¹⁰. Ten field evaluations sampled seven distinct times.
At each time we divided the largest acceleration difference by the
rms control acceleration in the same region. The largest ratios over
time were 4.12 × 10⁻⁹ inside the zoom and 6.86 × 10⁻⁹ across the box.
Both passed the 10⁻⁷ threshold. Pooling times instead gives ratios
of 4.12 × 10⁻⁹ and 6.91 × 10⁻⁹ for 28,266 and 163,840 samples.

The measurements cover three gas steps before star formation. The
running G451 integration uses a different executable. A [separate
test](../../g451_q29_remap_1924418/) checks that executable at
redshift 29. The production timetable uses measured production rates.

The full logs and binaries remain under
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_z39_remap_replay_jkDLy3yM`.
All four rank log manifests and the build, input, binary, parent and
output manifests passed verification there. The original compiler and linker
records are stored here with lossless gzip compression.
