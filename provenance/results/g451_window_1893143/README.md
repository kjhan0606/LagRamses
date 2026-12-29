# G451 QUMOND restart if the redshift 39 forecast exceeds 46 hours

The [direct continuation](../g451_next_1892570/README.md) remains the
default. The [latest estimate](../g451_resources_1891397/README.md)
for QUMOND from redshift 39 to 29 is 22.33 hours, rising to 43.98
hours at the largest observed slowdown. Slurm gives each run 46
hours. The estimated times for two shorter intervals at the same
slowdown are 21.46 and 22.91 hours. All estimates exclude queue time.
The extra restart requires a separate allocation and a full dump.

On 30 December 2026 Grammar registered job **1893177**. The script
stored by Slurm matched the [tested batch script](g451_next_1893143/job.sbatch)
at revision `344ad197f41c6f5dd3868b2c92439d7e42bb99e6`. The job waits
for 1892584 to end and 1891436, 1890199 and 1804899 to succeed. The
original submissions and dependencies are unchanged. No new hydro
job was submitted at registration.

## Decision at redshift 39

A successful direct submission ends the decision without submitting
any more jobs. The [alternative](../../tools/g451_next.py) requires
a failed direct check with exit code 1 and the specific time forecast
diagnostic. The job rejects a cancellation, a timeout, a partial
submission or an existing claim. The budget and resource calculations
must agree on the full QUMOND estimate. Both use the same measured
cost model. Only a stress estimate of at least 46 hours can activate
the alternative. Both shorter intervals and the direct ΛCDM interval
must individually fit the wall and update limits. The checks for the
executables, physics, mass history, stellar and sink populations,
storage, and rank memory still apply.

The launcher records a single claim for either route in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_direct_1804893_1804895`.
All child jobs require the launcher to exit successfully. If any
submission fails, inspect the claim before attempting recovery.

## Hydrodynamic outputs if the alternative runs

The direct ΛCDM branch uses eight ranks with 16 or 32 GiB per rank
under the existing memory rule. Both QUMOND segments use 16 ranks
with 20 GiB each and the original production binary. Neither segment
remaps the initial potential guesses. Each run sets noutput to 1,
match_aout to true, tout to 1e100 and both foutput and fbackup to
one billion steps. The cap is 512 updates per segment.

| Model | Read | Write | Redshift | Scheduled scale factor | Provisional bytes |
| --- | --- | --- | ---: | ---: | ---: |
| ΛCDM | 00005 | 00006 | 29 | 1/30 | 17,016,522,480 |
| QUMOND | 00005 | 00006 | 34 | 1/35 | 10,865,654,568 |
| QUMOND | 00006 | 00007 | 29 | 1/30 | 10,865,654,568 |

The provisional total of 38,747,831,616 bytes uses the latest available
outputs. GPFS had 39,090,141,528,064 bytes free at 03:26 KST. At redshift
39 the dispatcher uses the measured sizes and requires twice the
three-dump estimate plus 8 GiB. The final QUMOND restart repeats the
storage check using output 00006. The [midpoint calculation](../../tools/g451_window.py)
rereads the gas and particle inventory, MPI memory, wall times and actual
steps through redshift 34. If the updated estimate fails, the final
QUMOND evolution and the comparison cannot run. The comparison uses
both redshift 29 outputs and checks the lineage through redshift 34.

The preflight directory is
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_next_1893177`. The subdirectories
`l` and `mid` contain the planned first inputs on the split route.
The `q` subdirectory checks the original direct candidate only.
The last QUMOND deck requires the actual step at redshift 34.
The claim records each absolute path after Slurm assigns the ID.

- `/gpfs/kjhan/RAR_QUMOND/runs/g451_z29_l_<id>/effective.nml`
- `/gpfs/kjhan/RAR_QUMOND/runs/g451_z34_q_<id>/effective.nml`
- `/gpfs/kjhan/RAR_QUMOND/runs/g451_z29_q_<id>/effective.nml`

## Verification

Grammar job 1893143 passed [15 decision tests](g451_next_1893143/tests.log)
in two seconds. The example IDs and step counts come from a simulated
submission. Job 1893163 passed [eight restart tests](g451_split_check_1893163/tests.log)
in four seconds. The latter include the archived scheduled stop and
synthetic checkpoint chains for both routes. No test submitted hydro
jobs or wrote snapshots. Neither suite establishes equivalence of the
evolved solutions. Verify each compact directory separately with
`sha256sum --strict -c artifacts.sha256`. The input manifests also
reference files in the corresponding Grammar work directories.
