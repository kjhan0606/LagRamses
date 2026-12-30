# Time and CPU cost of advancing the G451 zooms

The third common output at a ≈ 0.01671340773 (z ≈ 58.832) supplies the initial conditions for all four short runs. Each model has its own matched comparison. The [staging script](../../tools/g451_scale_stage.sh) fixes the input file and the original four updates by digest. Both trials for a given model use the same production binary and physics. Each trial advances four coarse steps and writes no snapshots or backups.

## Inputs and jobs on Grammar

| Model | Original ranks | First trial | Larger trial | Memory per rank for the larger trial | Temporary restart files |
| --- | ---: | ---: | ---: | ---: | --- |
| ΛCDM | 8 | [32, job 1896315](../g451_rank_changes_1896170/1896315/policy.txt) | [128, job 1896551](l/policy.txt) | 4 GiB | [1896533](../g451_repack_1896533/layout.json), 17,016,534,280 bytes |
| QUMOND | 16 | [64, job 1895771](../g451_scale_check_1895780/q/policy.txt) | [128, job 1896552](q/policy.txt) | 6 GiB | [1896534](../g451_repack_1896534/layout.json), 10,852,326,808 bytes |

The two repartitioning jobs used revision `04c173d55`. They reversed the new ordering and checked 327 ΛCDM and 339 QUMOND arrays, including the complete particle ID words. The largest count of owned octs divided by the mean changed from 1.001 to 1.009 for ΛCDM and from 2.655 to 1.010 for QUMOND. These ratios describe the initial layout. They cannot measure workload balance inside each refinement level or time spent in MPI. At 128 ranks some ranks have no work on the finest levels. At 512 ranks at least half of the ranks would receive no planes of the 256³ base FFT in QUMOND. See the [layout calculation](../g451_star_layout_1896170/checks.txt).

All four trials were [pending](slurm.psv) at this check. The two 128-rank trials use revision `149d12f5a`. They leave the running zooms and the two existing z = 39 continuations unchanged.

## Reference measurements

Job [1896572](../g451_rates_1896572/rates.json) checked the staged layouts against the HDF5 headers and per-rank grid and particle counts. It reproduced the original [reference series](../g451_scale_check_1895780/README.md) from the production logs. The interval for each measurement runs from the end of update one through the end of update four. The models take different physical steps. We divide the measured change in ln a by elapsed hours to compare progress and report the cost in CPU core hours separately.

| Model | Mean seconds per step | Δ ln a | Seconds for the interval | Δ ln a per hour | Core hours for the interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| ΛCDM | 204.84 | 0.00270044 | 614.51 | 0.015820 | 1.366 |
| QUMOND | 435.33 | 0.00366674 | 1305.99 | 0.010107 | 5.804 |

Job 1896575 will [read the results](../../tools/g451_rates.py) after all four jobs terminate. An [afterany dependency](dependencies.txt) allows the report to record failed attempts. A time measurement alone cannot qualify a configuration. The report requires a successful Slurm exit, matching job and output records, successful restart overlap, and agreement of the four inventory checks. The [comparison code](../../tools/g451_scale.py) also tests the advancing scale factors and the QUMOND time, mesh sequence, residuals and rms acceleration. Agreement of the global rms alone cannot establish local force agreement. Hardware placement and the distribution of domains may both change between trials. The report has no authority to switch the production ranks.

## Matched output at z ≈ 49

At 10:18 KST on 30 December 2026 the running ΛCDM job 1804836 had completed update 613 at z = 56.612. Job 1896572 recorded a digest of the complete log prefix and used the scale factor after cooling and cumulative time for each completed update. Over the last four, twelve and forty-one intervals the costs were 213.20, 212.20 and 210.25 seconds per update. Each window predicts 158 further updates to the expansion factor of QUMOND output 00004 (a = 0.0200071573). The estimated end falls between 19:32 and 19:40 KST including about 189 seconds for output and termination. This spread measures sensitivity to the fitting window only.

With the same rates the subsequent ΛCDM segment to z = 39 would take 14.55–14.75 hours. The [QUMOND forecast](../g451_budget_1890312/budget.json) for that segment gives 19.60–19.63 hours and up to 38.65 hours if the largest previous slowdown recurs. These estimates exclude queue time. The early gas rates cannot predict the time to a resolved rotating galaxy.

Check this directory with `sha256sum --strict -c artifacts.sha256`. The three sibling job archives use `grammar.sha256` for compact files. The detailed input manifests refer to the Grammar run directories.
