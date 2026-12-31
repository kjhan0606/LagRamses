# Prepared G451 inputs for the L13 run and L12 control

Grammar job 1914078 ran from 03:02:34 to 03:05:08 KST on
1 January 2027. Two CPUs ran the L12 truncation and L13 hydro input
preparation concurrently in one allocation. Both workers exited
successfully. The Slurm batch step recorded 26.28 GiB of peak RSS
within the 44 GiB memory request.

Both workers read the verified initial conditions from job 1912083.
The L12 output supplies the common fields for the lower-resolution
control. The L13 output includes the primordial gas fields and the
[effective namelists for ΛCDM](lcdm.nml.gz) and [QUMOND](qumond.nml.gz).
The input preparation
wrote no simulation snapshots. The [hierarchy estimate](capacity.json)
anticipates 39,303,563 initial AMR octs and 275,124,942 CDM particles
throughout the ΛCDM box. The reader checks the actual inventory.

The new first-step jobs are 1914115 and 1914116 for the L12 control,
and 1914117 and 1914118 for ΛCDM and QUMOND at L13. At 03:06:46 KST
both L12 first-step jobs started. The first-step namelists advance
one coarse step and suppress snapshots and backups. The registered
L12 continuations follow the [verified first steps](../g451_l12_first_1914115_1914116/).
The L13 controller waits for both L13 first-step checks.

The [registration events](rebinding.jsonl) list the replaced pending
jobs, new submissions, and dependencies. Each new batch script and
resource request was checked before release. An initial registration
attempt was rolled back before any of those jobs ran because Grammar's
one-core submit policy overrode the hold on a controller. The successful
registration applied the hold explicitly and verified priority zero.

## L13 first-step preflight

On 1 January we ran the pinned deck and memory checks for both queued
jobs on the prepared inputs from 1914078. The Slurm batch scripts
matched their Git revisions. The [preflight record](l13_first_preflight.json)
identifies the two effective namelists, verifies the physics and
output settings, and records the memory forecasts. The first steps
request 512 GiB for ΛCDM and 1,536 GiB for QUMOND. The estimated
minima with headroom are 343.6 GiB and 1,086.2 GiB, respectively.
The checks use the predicted L13 mesh and prior L12 memory
measurements. The L13 runs will establish the actual peak memory.
