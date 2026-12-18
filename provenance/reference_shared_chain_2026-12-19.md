# Shared-node scheduling for the calibrated early zoom pair

The pending QUMOND series 1782152 explicitly requested one node and
set `I_MPI_FABRICS=shm`. It could not follow the user's instruction to
leave the node count unspecified. The job had not started. Lambda CDM
1782153 and analyses 1782173 and 1782181 depended on the original IDs.

Commit d7d29080 removes the node directive, requests 16 CPU tasks with
20 GiB per CPU, and selects Intel MPI `shm:ofi` with the TCP provider.
The actual Slurm batch script for the replacement has no `--nodes` or
`--exclusive` directive. Slurm currently reports `NumNodes=1-1` for
the queued allocation. Removing the directive does not itself prove a
multi-node allocation or QUMOND accuracy across nodes.

The replacement QUMOND 1782177 waits for verified response 1782088.
Lambda CDM 1782178 waits for 1782177. Their effective namelists match
the cancelled predecessors byte for byte. The QUMOND schedule requests
one step-8 checkpoint, estimated 12–16 GiB with a 32 GiB budget. The
Lambda CDM schedule requests one output at a=0.01007596192292711,
estimated 16–22 GiB with a 40 GiB budget. Both suppress backups. At
staging, /gpfs had about 164 TiB available and the user quota was
unlimited. No new simulation has started as a consequence of staging.

After checking both staged namelists and their dependencies, we marked
the new jobs audited and released them to their existing dependencies.
We then cancelled only pending jobs 1782152, 1782153, 1782173 and
1782181. The original staged inputs remain in place. Analysis 1782207
waits for 1782178 and the verified pilot 1782171. Analysis 1782208 waits
for 1782207. The new analysis launchers use the same analysis programs
as the pilot and accept the replacement job IDs explicitly. A subsequent
reference seed analysis 1782224 also waits on 1782178. Other running
calculations and their outputs were not changed.

The zoom outputs remain early-time tests, not formed galaxies. If the
scheduler places ranks on different nodes, verify cross-node source,
force and restart behavior before making a production-accuracy claim.
