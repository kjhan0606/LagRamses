# Paper IV review of 22 cancelled Grammar jobs

On 22 December 2026 we checked the submitted commands, saved batch scripts,
scheduler dependencies, completed products and current zoom programme.
The priority is the first resolved G451 rotation-curve comparison between
ΛCDM and QUMOND. The first common snapshot requires 1801899 then 1801900.
Its timing forecast is 1807256. The stellar census and candidate profiles
are 1805156 and 1807177. These jobs have viable dependency chains.

| Cancelled Grammar jobs | Original purpose | Decision |
|---|---|---|
| 1766150, 1766151 | Evolve the old G434 ΛCDM branch to the QUMOND z≈49 output and compare them | The old QUMOND prerequisite 1765640 failed. The current paired G434 zoom already has step-621 jobs 1804924 and 1804925 and later matched outputs. |
| 1766269, 1766339, 1766408, 1766425, 1766655, 1766662 | Velocity, density peaks, inflow, Jeans sampling, tagged gas and refinement on the old G434 branch | The scripts require the old snapshots or the 1766151 pair. These diagnostic quantities are optional for the current rotation-curve measurement. The current G434 pipeline includes an inventory and stellar and gas analysis, 1804929, 1805155 and 1807176. It does not reproduce all six legacy measurements. |
| 1789434, 1789437, 1796006 | Step-320 matched ΛCDM output, field comparison and trajectory at the l_PP site | The split integration has its own validated-input path and queued jobs 1798653, 1798655 and 1798656. |
| 1792224, 1792225, 1792235, 1798991 | Gas-shell contraction at the two control sites and offsets between them | The live shell jobs 1798970 and 1804276 feed 1804293. The earlier jobs encode the superseded parents in their input paths. |
| 1792256, 1792257 | Excess gas masses at step 320 | The two replacement branches have queued analyses 1798969 and 1804273. |
| 1797790, 1797850 | Angular momentum in the ΛCDM parent and matched gravity at z≈9 | 1798832 and 1798833 completed using the verified density-peak catalogue 1798823. Both completion markers and the archived parent identities were checked. |
| 1797791, 1797851 | QUMOND parent-box angular momentum and gravity with half the integration step at z≈9 | Optional time-step sensitivity tests. The producer 1797701 failed, its run directory has a FAILED marker, and catalogue job 1797726 was cancelled. The standard-step data cannot support a half-step comparison. Revisit if a parent-box conclusion needs this sensitivity result. |
| 1801583 | Dense gas and stellar births in the control at z≈71 | The shorter-step ΛCDM integration 1805170 feeds the replacement census 1805172 with QUMOND job 1793734. This control can proceed independently of the G451 zoom. |

Submissions and dependency changes made in this review both total zero.
Completed comparison products are distinct from queued replacements.
See the [G434 evolution schedule](results/g434_z39_submissions_1804926/),
[split shell measurements](peak_split_measurements_2026-12-21.md),
[recovered parent calculations at z≈9](peak_lwide_2026-12-21.md),
[stellar census replacement](results/qpp_half_preflight_1805159/), and
[G451 first-output forecast](results/g451_pair_eta_1807253/).
