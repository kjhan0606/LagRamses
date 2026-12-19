# Calibrated QUMOND zoom continuation

Grammar job 1782466 waits for both the checkpoint restart comparison 1782448
and the shared-node QUMOND first-step comparison 1782433. It then resumes
the calibrated, matched-phase QUMOND hydro zoom at step eight and advances
to step 161. The saved scientific checkpoint is at step 160. The earlier
un-calibrated pilot reached step 122 in about nine hours on 16 CPU ranks;
this is a scheduling reference, not a guaranteed completion time.

The request uses 16 MPI ranks, 20 GiB per rank and a 22-hour wall limit,
without explicit node-count or exclusive-node directives. The effective
namelist is generated at
`/gpfs/kjhan/RAR_QUMOND/runs/peak_calibrated_segment_1782466/effective.nml`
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
