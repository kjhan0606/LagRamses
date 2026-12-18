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

The replacement QUMOND 1782177 passed verified response 1782088 and
started on grammar099 with 16 CPU tasks. Lambda CDM 1782345 waits for
1782177. Their effective namelists match the cancelled predecessors
byte for byte. The QUMOND schedule requests
one step-8 checkpoint, estimated 12–16 GiB with a 32 GiB budget. The
Lambda CDM schedule requests one output at a=0.01007596192292711,
estimated 16–22 GiB with a 40 GiB budget. Both suppress backups. At
staging, /gpfs had about 164 TiB available and the user quota was
unlimited. No new simulation has started as a consequence of staging.

After staging, inspection of the submitted arguments exposed an error
in `peak_reference_checkpoint.sh`. The launcher used the QUMOND job
ID as the Lambda CDM dependency but did not pass the ID as the third
script argument. The Lambda CDM script requires that argument to locate
the QUMOND checkpoint. Commit 7f6a0cab fixes the launcher. We held the
affected Lambda CDM job 1782178, submitted 1782345 with explicit argument
1782177, and checked the Slurm submit record and the unchanged namelist.

Analysis 1782356 waits for 1782345 and reads the verified pilot 1782171.
Analysis 1782357 waits for 1782356. Reference seed analysis 1782358
also waits for 1782345 and explicitly receives both new job IDs. The
replacement analysis launchers use the same analysis programs as the
pilot. We checked the completed pilot inputs before releasing the new
chain. We cancelled only the now-superseded pending jobs 1782152,
1782153, 1782173, 1782181, 1782178, 1782207, 1782208 and 1782224.
The original staged inputs remain in place. No running calculation
or completed output was cancelled or removed.

The zoom outputs remain early-time tests, not formed galaxies. If the
scheduler places ranks on different nodes, verify cross-node source,
force and restart behavior before making a production-accuracy claim.
