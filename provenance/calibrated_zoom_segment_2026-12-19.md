# Calibrated QUMOND zoom continuation

**Recovery on December 19.** See the [updated job dependencies](peak_segment_recovery_2026-12-19.md). The original schedule below predates the node failure.

Grammar job 1782728 replaces pending job 1782466 and waits for both the
checkpoint restart comparison 1782448 and replacement shared-node QUMOND
first-step comparison 1782719. The original MPI check 1782433 failed its
fixed grid-capacity check. The replacement restores the reference's per-rank
capacity; its scientific comparison is still pending. The new segment resumes
the calibrated, matched-phase QUMOND hydro zoom at step eight and advances
to step 161. The saved scientific checkpoint is at step 160. The earlier
un-calibrated pilot reached step 122 in about nine hours on 16 CPU ranks;
this is a scheduling reference, not a guaranteed completion time.

The request uses 16 MPI ranks, 20 GiB per rank and a 22-hour wall limit,
without explicit node-count or exclusive-node directives. The effective
namelist is generated at
`/gpfs/kjhan/RAR_QUMOND/runs/peak_calibrated_segment_1782728/effective.nml`
after its prerequisite checks. It sets `nrestart=1`, `nstepmax=161`,
`noutput=1`, `aout=1.1`, `tout=1e100`, `foutput=160` and `fbackup=1e9`.
It links the existing step-eight checkpoint and writes one new step-160
checkpoint, estimated at 12–16 GiB; no backup is scheduled. The job's total
new-output budget is 32 GiB and it requires at least that much free space at
launch. On submission the `/gpfs` filesystem reported 164 TiB available;
user quota reported no block limit.

The job checks source hashes and both prerequisite results, solver and
cooling failures, inventories, output count, and the output checkpoint. Its
audit inherits no-birth expectations from the earlier step-160 pilot; a
failure of those expectations must be examined rather than interpreted as
necessarily unphysical. This is an early-universe continuation, not a
formed galaxy, a completed ΛCDM comparison, or a measured RAR.

## Matched ΛCDM continuation

Grammar job 1782492 waits for replacement QUMOND segment 1782728 and calibrated
early ΛCDM job 1782345. After successful validation, 1782728 publishes its
output under the unused former 1782466 path as a symbolic link for previously
pinned consumers; `origin.txt` records the actual job. The ΛCDM job reads the
QUMOND step-160 checkpoint's actual expansion
factor and starts the calibrated ΛCDM zoom from its original initial
conditions, stopping at that same factor. The previously validated early
ΛCDM executable and calibrated gas and CDM fields are reused. Running from
the initial state avoids assuming that a ΛCDM restart at the early checkpoint
has already been validated.

The job requests eight MPI ranks, 32 GiB per rank and up to 12 hours; it
does not request a node count or exclusive access. On start it creates
`/gpfs/kjhan/RAR_QUMOND/runs/peak_calibrated_lsegment_1782492/effective.nml`
with `nrestart=0`, `nstepmax=160`, `noutput=1`, `match_aout=.true.`,
`aout` set to the QUMOND checkpoint's actual expansion factor, `tout=1e100`,
and `foutput=fbackup=1e9`. It writes one full snapshot, estimated at 16–22
GiB, and no backup. The output budget and minimum free-space check are 40 GiB.
The job audits the prior calibration, checkpoint time, hydro and gravity
settings, all rank logs, inventories and output snapshot. Its no-birth
inventory assumptions can fail if a physical birth occurs and must then be
examined. Completion of either job alone does not establish a matched pair.
