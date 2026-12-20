# Group 434 QUMOND timeout recovery

Job 1765640 restarts at step 195 from output 00005 and targets
`a=0.020` in one new output, with a 42-hour limit ending at
2026-12-20 16:28:22 KST. Recent coarse steps took about 1800 s.
At step 213 the scale factor was 0.01566. These measurements suggest
a substantial timeout risk but do not determine the future step rate.

Job 1780974 is eligible from 2026-12-20 13:28:22 KST. Its pinned
script `g434_checkpoint_request.sbatch` requests 2 CPUs, 1 GiB and
5 minutes. It specifies no node count or exclusivity. It checks the
parent and application-step identities, recent timesteps, free space,
quota, existing output and signal history. Only if a conservative
forecast says the target is unlikely and enough time remains for the
write will it request one nonterminating USR1 output. The action needs
at most one approximately 24 GiB checkpoint and does not itself stop
the simulation. The calculation's original effective input is
`/gpfs/kjhan/RAR_QUMOND/runs/qumond_g434_sources_1765640/effective.nml`.
Its original output policy requests a single target snapshot. If a
checkpoint is requested and the original target is subsequently
reached, two new outputs can exceed that policy and the original
runner may fail its output audit. A late helper allocation may also
prevent any checkpoint. A queued helper is not proof of a saved file.

Job 1781009 has `afterany:1765640`, uses 2 CPUs and 4 GiB for at most
one hour, and does not alter the original run. If the normal parent
completion marker is absent, it checks complete outputs 00007 then
00006 against the prior checkpoint's model metadata, synchronized
QUMOND step and source generation, rank logs, and computes a file
SHA-256. It labels a passing result `restart_candidate_not_restart_validated`.
A real restart, source/particle inventory and force checks remain
necessary before continuing the scientific comparison.

The original stage 1778681 depends on `afterok:1765640`; 1778717
and 1778718 follow it. Both 1778681 and 1778717 were submitted with
`--kill-on-invalid-dep=yes`. On a parent failure or timeout they can
be cancelled, and a separately audited checkpoint does not repair
those jobs. Preserve the original data and rebuild the staging and
comparison chain against an independently verified resumed output;
do not present the existing dependency chain as recovered.

The checkpoint scheduler guard was tested against far-target,
near-target, insufficient-time, truncated-log and discontinuous-step
cases. The HDF5 audit accepted a synchronized synthetic candidate and
rejected a candidate with a mismatched previous QUMOND step. Neither
fixture is a live QUMOND restart test.

## Conditional restart and bounded continuation

Job 1781138 waits for the candidate audit with `afterany`. It skips a
normal parent completion, a target snapshot, or an explicit no-candidate
result. For a valid pre-target candidate it verifies the HDF5 hash and
runs one synchronous step using the original executable, 16 MPI ranks,
no extra dump, and no fixed node count. The receipt records its actual
rank-to-host placement. Endpoint thermodynamics and source inventories
are checked within the stated diagnostic scope.

Job 1781296 waits for 1781138 with `afterany`. It enters the pilot only
if the one-step marker and manifests pass. A second no-dump step in the
same allocation checks the initial state and rank placement again. The
remaining time and measured step costs set a conservative segment of at
most 48 steps. The job requests one output at the first of `a=0.020` or
the segment boundary. A USR1 warning two hours before the limit may
write a separate checkpoint. The budget allows two 24 GiB outputs and
4 GiB of logs, and the free-space check requires 104 GiB. A long step or
slow I/O can still exceed the warning interval.

Job 1781297 waits for 1781296 with `afterany` and independently audits
complete snapshots. It distinguishes a completed target, a completed
intermediate segment, and a timeout candidate needing a new restart
check. It does not submit a further segment or reconnect the cancelled
original LCDM chain. Neither the new checkpoint nor the actual resumed
trajectory exists at the time of this record. The continuation and
its two-output warning path have been tested on archived data and
synthetic cases, not on a live warned run.

## Read the verified epoch after recovery (20 December)

Grammar 1791876 depends on `afterok:1781297`. It independently reads
the step and scale factor from the final verified output, including
when a warning produced an earlier dump. The script distinguishes a
segment from the target. A skipped or incomplete audit yields a hold.
The job neither changes the original dependencies nor starts LCDM.
[An archived pair](results/g434_verified_epoch_1791873/) passed the
snapshot checks but the LCDM trajectory failed before cooling.

## Isolate the ΛCDM reconstruction choice

Grammar 1791896 uses runner 9c3863be and the binary from preflight
1767663 (14dd979a). Both short tests start fresh at z = 99. They use
the original matched Group 434 ICs and stellar tables. The first uses
the monotonized central slope limiter (type 2). The second changes
only the limiter to minmod (type 1). The two integrations share the
HLLC flux, Courant factor 0.4, synchronized levels and eight MPI ranks.
The diagnostic checks particle inventories at the native sink rebuilds.
It measures rank-local negative internal energy reports in both runs.
The step counts are equal but the adaptive time grids can differ.

The effective files are under
`/gpfs/kjhan/RAR_QUMOND/runs/g434_slope_pair_W8MjlTtE/` in
`moncen/effective.nml` and `minmod/effective.nml`. Both use eight steps,
one unreachable aout of 1.1, tout of 1e100, and foutput and fbackup
of 1e9. Expected snapshot and backup storage is zero. The binary and
logs have a 4 GiB allowance. Available space was 136 TiB at staging.

Read `result.json` after checking the manifests. The completion marker
only reports that the experiment ran. An alert in minmod rules it out
as a sufficient fix here. If the control fails to reproduce the problem,
the experiment is inconclusive. Even a clean minmod log would still
require tests through the target and checks on numerical diffusion.
No production dependency or gravity-model parameter changes.

## Outcome and time step test

[Grammar 1791896](results/g434_slope_pair_1791896/result.json)
finished both eight-step runs. We verified the input, staging and
output manifests. The diagnostic returned minmod_failed. All alerts
came from level 8. The final scale factors differed by 7.61e-5 in
relative terms.

| Limiter | Reports | Lower bound on negative leaf visits | Minimum internal energy density in code units |
|---|---:|---:|---:|
| Monotonized central | 14 | 2,038 | −1.149e-12 |
| Minmod | 8 | 243 | −8.964e-13 |

A cell can appear more than once. Both global histories stay positive
while local cells fail before cooling. Changing the limiter alone
does not solve the problem. The compact archive has its own digest.
The original manifests also refer to logs and inputs on Grammar.

Grammar 1792251 started after 1791896. Runner e92fd878 keeps minmod,
HLLC, the original physics and the same executable. It halves the
Courant factor from 0.4 to 0.2 and allows 18 steps to cover the
previous interval. Remapping occurs at step zero in both tests
(nremap 20 versus 10). Compare elapsed physical expansion as well
as the actual time steps before judging the effect on the alerts.
No pressure fix or production restart was enabled.

The effective file is
`/gpfs/kjhan/RAR_QUMOND/runs/g434_courant_bKdvT9yn/trial/effective.nml`.
This test uses eight MPI ranks with 32 GiB per rank for up to three
hours. The single aout of 1.1 and tout of 1e100 are unreachable.
Both foutput and fbackup are 1e9. No snapshots or backups are due.
The allowance for logs and executable is 4 GiB, with 132 TiB free at
staging.

## Measuring the cost of the native pressure correction

The minmod run at Courant factor 0.4 produced 243 negative leaf
visits in eight steps. Grammar 1792392 repeats this run using
a4d50079. It enables pressure_fix with beta_fix = 0, so the native
dual energy method can replace total energy only if the thermal
energy inferred by subtraction is negative. The test does not change
the runs in the production queue.

We first require the linker to reproduce the executable from
1767659 byte for byte. We then add a [passive wrapper](tools/g434_dual.f90)
around set_uold. After this routine returns, unew includes the source
terms and uold includes the pressure correction. We measure both
states on owned leaves before the final gravity kick. The wrapper
checks density, momentum and the passive fields for equality. The
mask selects cells where field 18 exceeds half the gas density,
regardless of level. It traces the selected material and does not
establish membership of a future galaxy.

The [analysis](tools/g434_dual.py) checks the volume of the leaves at
every step, counts cells with nonpositive thermal energy and sums
both signed and absolute corrections in code units. The sum of
absolute corrections relative to the last thermal energy measures
their scale. It is not a conserved physical energy across epochs.
The usual diagnostic after the gravity kick runs separately.

The eight MPI ranks use 32 GiB each for at most two hours.
The effective file is
`/gpfs/kjhan/RAR_QUMOND/runs/g434_dual_EsRQsrTO/trial/effective.nml`.
One unreachable output at a = 1.1, tout = 1e100 and intervals of
1e9 for foutput and fbackup imply no snapshots or backups.
The log and executable allowance is 4 GiB with 137 TiB free.
