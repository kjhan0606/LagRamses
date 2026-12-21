# Calibrated L14 zoom after the Grammar node failure

At step 159 the launcher for 1782728 reported the failure of grammar075.
Slurm restarted the job in the same directory. The second attempt refused
to overwrite the claimed directory. No verified step-160 dump was available.
The previous logs and the cancelled step-320 input directory are intact.

| Job | Prerequisite | Output |
|---|---|---|
| 1789254 | Verified step 8 of 1782177, restart 1782448 and MPI check 1782719 | QUMOND step 160 |
| 1782492 | 1789254 and verified early ΛCDM 1782345 | ΛCDM at the measured step-160 expansion factor |
| 1782551 | 1782492 and completed 1782544 | Common velocity and acceleration increments |
| 1782602 | 1782492 | Growth of block-averaged gas contrast |
| 1789261 | 1782492 | Velocity and gravity covariance with bulk and gradient terms |
| 1789313 | 1789254 | QUMOND step 320 and an overlapping restart interval |

The pinned ΛCDM runner and the three analyses read the verified QUMOND
output through the former 1782466 path. They must check the completion
marker and manifests. The producer records its actual ID in origin.txt.
The earlier pending analysis jobs 1782805 and 1782816 pointed directly at
the failed output. Job 1789261 combines the two measurements.

The two replacement QUMOND runs disable automatic requeue. Each has
16 ranks, 20 GiB per rank, shared placement and a 22-hour limit. The staged
decks match their original hash manifests. Both have noutput=1, aout=1.1,
tout=1e100 and fbackup=1e9. Each writes a single periodic HDF5 dump and
checks that no other snapshot or backup was created. Free space was
160 TiB at staging. Each runner checks for 32 GiB at launch.

| Effective namelist | Revision | Restart | foutput | nstepmax | Dump estimate |
|---|---|---:|---:|---:|---:|
| /gpfs/kjhan/RAR_QUMOND/runs/peak_calibrated_segment_1789254/effective.nml | e895106c | 1 | 160 | 161 | 12–16 GiB |
| /gpfs/kjhan/RAR_QUMOND/runs/peak_q320_1789313/effective.nml | 91845fdc | 2 | 320 | 321 | 10–16 GiB |

Job 1789313 replaces cancelled job 1782680. The step-320 runner uses
the same mode-63 executable and two-cell source widths as the parent.
The restart changes only the three schedule entries above. Neither a
successful launch nor the absence of stars at the first checkpoint proves
that these runs will pass the no-birth and overlap tests.

## Conditional recovery of 1789313, 20 December

The l_PP QUMOND integration was at step 213 with about nine hours
remaining on its allocation. Several recent steps took about 1,300 s.
Slurm declined the increase in the time limit. The original job and
dependencies have not been changed. No signal was sent to request
a dump. A premature output would change the numbering of the file
needed for the step-320 comparison.

[Grammar 1796025](results/peak_q320_check_1796025/check.json)
verified the step-160 state from 1789254, including all rank logs,
the full snapshot digest, source mode 63, force generation, clock,
and 47,607,589 leaves. It checked the executable and input digests
of 1789313. It tested the decision to run again with artificial
accounting records, partial outputs and a broken output link.
The test ran no simulation.

Grammar 1796032 uses wrapper 4f629dff and the original runner
91845fdc. It depends on unsuccessful termination of 1789313.
The wrapper additionally requires a single TIMEOUT record for
that job, name and account owner with no newer output or backup.
If accounting is unavailable or a partial snapshot exists, the
wrapper stops. Only the branch with an unambiguous timeout starts
the MPI calculation. The job disables automatic requeue. A successful
1789313 makes the dependency invalid and Slurm cancels 1796032.

The input at
`/gpfs/kjhan/RAR_QUMOND/runs/peak_q320_1796032/effective.nml`
is byte identical to that of 1789313. It reads output 00002 and
requests only the step-320 HDF5 file (10–16 GiB). The settings are
nrestart=2, nstepmax=321, noutput=1, aout=1.1, tout=1e100,
foutput=320 and fbackup=10⁹. No additional backup is due. The file
budget is 32 GiB, with 113 TiB free at staging. The allocation is
16 MPI ranks with 20 GiB per rank for up to 48 hours. The run uses
the original CPU and MPI settings, cooling, UV heating, enrichment,
stellar and AGN prescriptions. Dust and radiative transfer are off.

This reservation is conditional. Do not attribute a completed step
or snapshot to it before both the runner and wrapper pass. The
downstream jobs including 1789434 and 1790789 still use the original
producer. If the replacement is needed, verify its output and restore
the consumers with the actual producing job ID and path. Keep the
old directory intact.

## Cost of regridding on the l_PP QUMOND trajectory

[Grammar 1796542](results/peak_q320_timing_1796542/forecast.json)
used a copy of the log of 1789313 through the end of update 216.
The previous segment timings match its complete summary. Among
the 56 subsequent updates after restart initialization, 22 had
unchanged leaf counts and a median elapsed time of 272.09 s.
The other 34 had changes in the leaf count and a median of
1293.95 s. Equal counts alone do not rule out changes to the grid.

In the first and last twelve updates used for comparison, the
median sums of the two iteration counts were 34 and 246.
The median numbers of publications with nonzero iterations were
one and two. Seconds per summed iteration fell from 7.98 to 5.28.
This is a ratio of whole step cost to reported work. It is not
a profile of the solver in isolation.

The measured prefix already takes 14.22 hours. With 104 updates
left, including the overlap, the 22-hour allocation would allow
at most 269.26 s per remaining update before other costs. Repeating
the prefix and following the latest 12-step median gives 51.66 h,
above the 48-hour retry. The estimate assumes a similar partition
and evolution. Slurm accounting, rather than this extrapolation,
determines whether a retry is permitted.

## Two restart intervals for l_PP

The initial preflight 1796587 rejected the two-space indentation
of cooling, metal and dust parameters. [Grammar 1796602](results/peak_q320_preflight_1796602/)
checked the unchanged original namelist digest and each unique
setting after trimming whitespace. It read and verified the step-160
snapshot (10,653,558,992 bytes, 47,607,589 leaves), including the
full checksum manifest, and rejected incorrect epoch, clock, step
and residual reports. The archived segment validator from 91845fdc
differs between the two stages only in the checkpoint indices,
start and stop. The preflight compared the launch environment
and MPI command with the archived runner, and tested the timeout
guard with both positive and negative cases. It did not execute
a new simulation.

Both staged inputs use the original executable, MPI placement rule,
16 ranks with 20 GiB per rank, TCP over OFI and a 42-hour
allocation on shared nodes per stage. The source mode is 63 with baryons, cooling
and heating, enrichment, stellar and AGN prescriptions, without
dust or radiative transfer. The previous segment found no stellar
birth. The two jobs preserve noutput=1, aout=1.1, tout=1e100 and
fbackup=10⁹. Only the periodic output at the indicated stop is due.
Each stage requests one 10–16 GiB synchronized dump, with separate
32 GiB budgets. Space at staging was 102 TiB.

| Job | Effective input | nrestart | nstepmax | foutput | Output |
|---|---|---:|---:|---:|---|
| 1796620 | /gpfs/kjhan/RAR_QUMOND/runs/peak_split_1796620/effective.nml | 2 | 241 | 240 | 00003 |
| 1796621 | /gpfs/kjhan/RAR_QUMOND/runs/peak_split_1796621/effective.nml | 3 | 321 | 320 | 00004 |

The staged namelists match the preflight files byte for byte.
Their SHA-256 digests in order are
`31779803af813d8c2a13887ae49a7a35d3531d86abfe4c59d31f8b1d9fa60391`
and `972bb1de38fd6803dba6d9f5d4964498938029c2a375eb96a12b6aa365f269ad`.
Step 240 is an overlap for the force and clock comparison.
Downstream consumers must distinguish the split step-320 file
00004 from the single-segment file 00003. Do not present the
intermediate snapshot to the existing step-320 consumers.

### Verified dependencies at 23:59 KST on 20 December

Both jobs use df8c15ba and preflight 1796602. They were staged under
a user hold and released after checking both inputs and extending
the pending fallback dependency. Slurm confirmed the following.

* 1789313 continued to run without intervention.
* 1796620 waits on afternotok:1789313. The script independently
  requires a unique TIMEOUT record for 1789313, with no new dump
  or backup and matching inputs, before starting the simulation.
* 1796621 waits on afterok:1796620 and requires the verified
  step-240 manifest and checkpoint. Both new stages disable requeue.
* 1796032 keeps its original afternotok:1789313 and now also requires
  afternotok:1796620. Thus it cannot repeat the old trajectory while
  the first split stage runs or after that stage succeeds. Its own
  timeout guard remains in force.

No new segment was running or verified at this check. No existing
consumer has been redirected. If 1796621 succeeds, downstream
validation must first verify its actual directory, overlap, and
output number before submission.

### Selecting the checkpoint for a matched comparison on 21 December

For l_PP use the actual producer and check its ancestry before launching
the matched ΛCDM continuation. Job 1789313 or replay 1796032 writes
step 320 to output 3. The split run writes step 240 to output 3 and
1796621 writes step 320 to output 4. The verifier checks each generation,
executable, parent links, manifests, HDF5 header and measured epoch.

[Grammar 1796640](results/peak_q320_routecheck_1796640/tests.json)
checked the real step-160 data and rejected 13 invalid cases. Later
headers in that test were fixtures. [Grammar 1796642](results/peak_calibrated_segment_compare_1796642/summary.json)
repeated the actual field comparison at z = 84.471. Its summary matched
1782551 byte for byte. For the first separation and first mask the
QUMOND and ΛCDM rms acceleration increments were 3.298e-15 and
4.085e-13 m s⁻². The corresponding velocity increments were 0.001615
and 0.21809 km s⁻¹. This compares early gas fields at equal scale
factor. No galaxy rotation curve or RAR can be inferred at this epoch.

For the next l_PP comparison, pass the producer ID after the step to
peak_calibrated_lsegment.sbatch. Pass the same ID and the matching
ΛCDM ID after the step to peak_calibrated_segment_compare.sbatch,
after the analysis name to peak_contrast_terms.sbatch and after ql to
peak_path_check.sbatch. For peak_compression_mass.sbatch pass only
the QUMOND ID after the prior analysis ID. The gas comparisons still
require the registered common epoch. No queued job was redirected.

[Grammar 1796663](results/peak_q320_consumers_1796663/tests.json)
checked the file selection for the three possible producers in synthetic
directories. It rejected 12 inconsistent directory, index, ancestry or
manifest cases and checked the five density readers statically. The
trajectory reader selected the expected info file in each fixture. Real
step-320 fields still require validation once a producer completes.

## Second zoom at q_PP on 21 December

At 03:21 KST job 1790730 was at update 256 of the segment through 320.
The previous three updates took 1293, 1299 and 1274 seconds. At that
rate another 64 updates alone would take about 23 hours. The allocation
had less than 20 hours left. This is an estimate. Slurm still listed
1790730 as running. Neither the running job nor its consumers were changed.

[Grammar 1797573](results/peak_q320_check_1797573/check.json) checked the
step-160 restart from 1790641 at a = 0.01169987779057891. It verified
the digests of the rank logs and the 10,653,559,552-byte HDF5 checkpoint
with 47,607,589 leaves. The q_PP and l_PP decks have the same digest
but the builds, sites and particle treatment differ. The check requires
source mode 127 at q_PP and 63 at l_PP and tests both Slurm identities.
It rejects incomplete writes, conflicting records and a different exit
state. The full files remain on GPFS. The archived manifests refer to
the original directories.

| Job | Required outcome | Purpose |
|---|---|---|
| 1797577 | 1790730 ends in TIMEOUT without any new output | Repeat the q_PP segment from 160 to 320 |
| 1797593 | 1797577 completes and its recovery record and HDF5 epoch pass | Evolve ΛCDM from the same initial realization to the measured scale factor |
| 1797594 | 1797593 succeeds with 1797577 in its input manifest | Compare velocity and gravitational acceleration increments |

The wrapper at 807cf0b0 runs the original QUMOND script at bef4d6ce
with step argument 320. It verifies a unique accounting record before
starting MPI. The other jobs use 6ad8607c. Both branches preserve the
stellar and AGN prescriptions, cooling, heating and enrichment. Dust
and radiation transport are off. The original branch depends on
success of 1790730, so at most one branch can produce a matched pair.
The replay does not provide replacement inputs to later z = 49 jobs.

* QUMOND uses 16 ranks at 20 GiB each for up to 48 hours.
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_segment_1797577/effective.nml`
  matches 1790730. With nrestart=2, nstepmax=321, aout=1.1 and
  foutput=320 it writes one 12–16 GiB dump.
* ΛCDM uses eight ranks at 32 GiB each for up to 22 hours.
  `/gpfs/kjhan/RAR_QUMOND/runs/peak_qpp_lsegment_1797593/effective.nml`
  matches 1790736. It uses nrestart=0, nstepmax=320, foutput=10⁹
  and aout=0.01387312356273937. The measured QUMOND scale factor
  must match to relative tolerance 10⁻¹¹. One 16–22 GiB dump is due.

Both decks use noutput=1, tout=1e100 and fbackup=10⁹. Together the
two dumps would use 28–38 GiB with a 72 GiB budget and 100 TiB free
at the second audit. The comparison uses one CPU and 32 GiB for up
to 45 minutes without any further snapshot. These jobs concern gas
perturbations at z ≈ 71.08, before a disc rotation curve can be measured.

At 03:27 KST Slurm reported 1790730 running. The original ΛCDM job
1790736 was pending on afterok:1790730. The replay waited on
afternotok:1790730. The two new consumers waited on afterok:1797577
and afterok:1797593, respectively. No replay was running.

## Bounded continuation from step 320 to z ≃ 49

At 04:13 KST on 21 December, 1789313 and 1790730 had reached steps
232 and 259. Their last reported intervals took 1,335 and 1,302 s.
The l_PP and q_PP allocations had about 3.3 and 19 hours left.
At 1,300 s per update a continuous 302-update run including the
overlap would take about 109 hours before other overheads. The
original z ≃ 49 jobs request 40 hours and use output 00003 as the
step-320 restart. A successful split recovery at l_PP would put
step 240 in that file and step 320 in output 00004.

The [alternative runner](tools/peak_z49_leg.sbatch) uses at most
81 updates per allocation, about 29.3 hours at the same rate.
Each leg includes an overlap. We compare the restored clock, the gas
inventory and the acceleration norm across that overlap. The rate
is an estimate and can change as the mesh evolves. No assumption
about a speedup from remapping enters the schedule.

[Grammar 1797878](results/peak_z49_plan_1797878/summary.json) ran
the [preflight](tools/peak_z49_plan.sbatch) at fd1f22a1. The revised
validator reproduced the two step-160 summaries for 1789254 and
1790641, including their hashes. It read both real snapshots and
checked the expansion factors of 153 updates in each case against
the uniform calculation. It tested 20 schedules and rejected 80
invalid inputs. The 320–621 boundaries use the reference clock.
No step-320 snapshot was available for this test.

| Interval | Final scale factor | First dump at step 320 is 00003 | First dump at step 320 is 00004 |
|---|---:|---|---|
| 320–400 | 0.01519421272347606 | 00003 → 00004 | 00004 → 00005 |
| 400–480 | 0.01671340772891731 | 00004 → 00005 | 00005 → 00006 |
| 480–560 | 0.01847235636963006 | 00005 → 00006 | 00006 → 00007 |
| 560–621 | 0.02000715729523397 | 00006 → 00007 | 00007 → 00008 |

The original l_PP run and the full retry use 00003. Only the split
recovery 1796621 uses 00004. Both q_PP paths use 00003. Apply the
[route checks](tools/peak_z49_leg.py) to the actual producer before
launch. Never use a different target as a substitute for a missing
checkpoint. Never run the continuous and segmented paths together.

Each proposed interval uses 16 ranks with 20 GiB per rank, a 42-hour
cap and the original MPI and physics settings. Across the four legs
per site, noutput = 1, aout = 1.1, tout = 1e100 and fbackup = 10⁹.
The foutput period equals the stopping checkpoint step. The single
periodic output per leg is a restart for the next leg or the final
comparison. At 12–16 GiB per dump, this amounts to 48–64 GiB per
site or 96–128 GiB for both, excluding logs. The read-only preflight
did not launch the legs or produce any new snapshots.

For a verified recovery, use the pinned runner at fd1f22a1 with its
full revision, site, step-320 producer ID, requested stopping step,
immediate predecessor ID and receipt 1797878, in that order.
For the first leg the immediate predecessor is the step-320 producer.
Stage an isolated directory named peak_z49_leg_JOBID in the RAR_QUMOND
runs directory. The file route.txt stores the last five arguments.
Copy the matching PRODUCER_STOP.nml from the preflight as effective.nml.
The runner verifies the staged manifest approved.sha256, site.txt,
revision.txt and AUDITED. Audit the actual path, available space and
output policy for each job. The old comparison scripts assume the
continuous output numbering. Match the final pair using its verified
producer, step 621 and measured scale factor before analysis.

## Restoring the comparison after the split at l_PP

At 06:33 KST on 21 December, Slurm gave 1789313 about one hour
to finish. The latest log showed step 238. Job 1790730 at q_PP
had reached 265 and had about 16 h 40 min left. Its recent updates
took about 1,300 s. Given the faster prefix, repeating the observed
prefix and extrapolating that rate to 320 suggests about 34 hours
for q_PP from 160. The existing 48-hour conditional replay at q_PP
remains in place. Both original jobs were running at the check.

[Grammar 1798650](results/peak_lsplit_check_1798650/) tested
a8e27df4 against the real ΛCDM output of 1782492. The new check
reproduced the earlier [summary](results/peak_lsplit_check_1798650/replay.json)
byte for byte, including 49,970,817 CDM particles, 441 cooling calls
and a peak fractional gas mass drift of 2.09e−9. It exercised the
clock and deck checks from the submitted [runner](tools/peak_calibrated_lsegment.sbatch).
The test rejected the scale factor at step 240 in place of 320 and
a mismatched scale factor at step 160. No new evolution ran in this test.

Only a verified split run can release this comparison. The original
1789434 requires success of 1789313. The split path requires a clean
timeout of 1789313 without a new output, followed by successful
1796620 and 1796621. Its ΛCDM job 1798653 checks the complete
QUMOND history and uses output 00004. The measured scale factor must
agree with 0.01387312356273937 to relative tolerance 1e−11.
The script checks the staged input byte for byte before launch.

The effective [namelist](results/peak_lsplit_check_1798650/effective.nml)
is at `/gpfs/kjhan/RAR_QUMOND/runs/peak_calibrated_lsegment_1798653/effective.nml`.
Only nstepmax and aout differ from 1782492. The ΛCDM job evolves
from the original initial conditions with active CDM, gas, gravity,
cooling and heating, enrichment, stellar feedback and AGN prescriptions.
Dust and radiative transfer are off. This does not imply that stars
or sinks have formed. With nrestart = 0, nstepmax = 320, noutput = 1,
match_aout enabled, tout = 1e100 and both periodic counters at 1e9,
one HDF5 dump is expected at the target epoch, about 16–22 GiB.
There are no scheduled backups. The budget is 40 GiB with 95.7 TB
free at staging. The request is eight CPU ranks with 32 GiB each
for up to 22 hours.

After 1798653 succeeds, [1798655](tools/peak_calibrated_segment_compare.sbatch)
compares acceleration and velocity increments on the common mesh.
[1798656](tools/peak_path_check.sbatch) checks reconstructed velocities
against the intermediate snapshot and integrates the gas paths.
Both jobs take explicit QUMOND and ΛCDM producer IDs. They read the
existing outputs and write no snapshots. These comparisons use the
same expansion factor in the two backgrounds. They cannot establish
that the same galaxy forms or that either field supports circular orbits.

At 06:38 KST, 1798653 was waiting on 1796621 and 1798655 and
1798656 were waiting on 1798653. Neither original zoom had stopped.

## Matched gas measurements on the q_PP recovery branch

The q_PP parents occupy the 100 comoving Mpc/h volume. The independent
six-target galaxy sample uses a different 25 comoving Mpc/h parent.
The original step-320 analyses referred directly to 1790730 and its
LCDM partner 1790736. For the conditional replay the same analyses
now check the timeout, step-160 checkpoint, executable revision and
QUMOND output manifest. A matched LCDM analysis also verifies that its
input manifest identifies that specific QUMOND calculation. These
read-only jobs write small tables and summaries and no new snapshots.

| Grammar job | Successful predecessor | Measurement |
| --- | --- | --- |
| 1804272 | 1797577 | Velocity gradient and residual relative to Newtonian baryons |
| 1804273 | 1797577 | Change in enclosed gas excess |
| 1804274 | 1797593 | Enclosed gas mass in the three gravity calculations |
| 1804275 | 1797593 | Contributions to the difference in gas density |
| 1804276 | 1797593 | Radial gas motion in shells |
| 1804277 | 1797593 | Gas displacements from the three saved epochs |
| 1804292 | 1804275 | Contribution of the gravitational boundary field |
| 1804293 | 1798970 and 1804276 | Compare the two sites at the recovered step |
| 1804294 | 1803898 | Matched velocity and acceleration differences near redshift 49 |
| 1804295 | 1803898 | Gas and CDM sampling in the same comoving aperture near redshift 49 |

The step-621 comparisons read QUMOND output 00007 from the four-leg
continuation and LCDM output 00001 from the matched rerun. They require the
completed chain, the numbered HDF5 output and the original site coordinates.
The final gas and force measurements are pending.

Slurm recorded TIMEOUT for 1790730 at 23:13:14 KST on December 21
after 30 hours and 2 seconds. Its last completed timing record is step
317 (1267.72 s). The log begins step 318. The run directory contains
only the pre-existing link to step 160, with no new checkpoint or
backup. The registered timeout guard accepts this state. The original
LCDM consumer 1790736 was cancelled by its dependency policy.
At 23:14 KST the replay 1797577 was eligible and waiting on scheduler
priority. Its LCDM partner 1797593 was waiting for replay success.
