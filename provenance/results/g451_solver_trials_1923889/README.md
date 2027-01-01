# Gravity solver trials for the G451 zooms

We keep the existing production binaries and the paired continuation.
At 07:58 KST on 2 January 2027 the [QUMOND log](progress.json) had
reached step 892 at redshift 32.54. Across the 113 recorded updates,
no cell reached the stellar birth level of 20. There were no stars
or sinks at the last census. The [ΛCDM leg](queue.psv) was pending.
The two production writers must pass the paired analysis before
the existing controller advances from redshift 29 to 24.

## Sharing the FFT setup between two Poisson solves

Each trial compares updates after the restart on the same allocation.
The models and outputs differ across trials, so the difference in speed
ratios cannot be attributed to rank count alone.

| Grammar job | Redshift | Ranks | Reference seconds per update | Shared seconds per update | Time saved |
|---|---:|---:|---:|---:|---:|
| [1917645](g451_fft_zoom_1917645/comparison.json) | 84.47 | 16 | 178.43 and 178.24 | 177.20 | 0.69% and 0.58% |
| [1917702](g451_z39_fft_replay_rbsAIQC6/comparison.json) | 39 | 64 | 143.885 and 144.705 | 139.235 and 137.615 | 3.23% and 4.90% |

The [first trial](../g451_fft_zoom_1917645/) ran reference, shared
and reference again. Only the second update of each run enters the
table. Total launcher time for the shared run lies between both
controls. The [second trial](../g451_z39_fft_replay_1917702/) used
reference, shared, shared and reference order. We average the last
two updates of each run. All four runs used 263 iterations across
ten force evaluations. In the zoom sample the largest acceleration
difference divided by the reference rms was 4.19 × 10⁻¹³ or less.
Across the full volume the corresponding bound was 5.32 × 10⁻¹³.
The comparison uses 28,266 zoom samples and 163,840 full-volume
samples including repeated measurements. The short trials cannot
establish long-term accuracy or predict speed after star formation.

## Reusing the previous potential after refinement

[Job 1921601](g451_live_remap_6DqvyS9f/comparison.json) used the
[dense test box](../g451_live_remap_1921601/) with elevated star
formation efficiency. Each run formed 65 stars and two black holes.
The peak difference in cell acceleration divided by the reference
rms was 1.40 × 10⁻⁸. The number of linear iterations changed from
174 to 173. The 408 temporary exports were absent after verification.
The [checksums](g451_live_remap_6DqvyS9f/exports.sha256) identify the
removed files. The separate 64-rank remapping trial 1921579 was
still waiting at registration. Neither test replaces a measurement
of stars in the G451 zoom.

## Sparse exchange on the 64-rank mesh

Grammar [1923889](sparse/submitted.txt) tests exchange of values
requested by local stencils against the full FFT exchange. The
[script](sparse/job.sbatch) builds the solver from the previously
[verified source](../g451_fft_check_1895905/) with the reader for
the saved domains at redshift 39. Each run uses the same binary and
[deck](sparse/effective.nml). We change only RAR_QUMOND_SPARSE_FFT.
The route counts include local copies. They cannot measure network
traffic. The checks compare the sampled force and density at each
epoch and require matched ranks, mesh histories and iteration counts.
The job has lower scheduling priority than production and writes no
new snapshots or backups. Its directory is
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_z39_sparse_replay_iGUUQISI`.
The [preflight](sparse/preflight.json) records an estimate.
The [queue sample](queue.psv) shows no confirmed start at registration.

Run `sha256sum -c bundle.sha256` and
`python3 -IsB verify.py | cmp - verified.txt` in this directory.
The three archived comparisons passed the original artifact checks
on Grammar. Original manifests reference additional files on Grammar.
