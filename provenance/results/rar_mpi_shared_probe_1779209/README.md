# MPI placement with no requested node count

Grammar 1779209 completed with exit code 0 using revision
d6d0b956924510d7497cdd60de54d57bd614aefb. The batch request specified
eight MPI tasks, one CPU and 1 GiB per task, with no node-count or
exclusive-node directive. Slurm reported `OverSubscribe=OK`. All eight
ranks ran on grammar032 and their MPI all-reduce returned the expected
sum. The source uses Intel MPI with `I_MPI_FABRICS=shm:ofi`.

The observed placement used one node. The job therefore establishes
successful single-node communication under an unpinned request, not a
new multi-node benchmark. An earlier [two-node QUMOND test](../qumond_g434_sources_1763427/README.md)
used the same Intel MPI fabric selection. It does not independently
validate every later executable or physical setting.

The old matched-Lambda-CDM jobs 1779077 and 1779078 remain pinned to
their originally submitted runner, which requests one node and exports
`I_MPI_FABRICS=shm`. The source changes in this revision apply to future
submissions, not those queued job copies. Existing dependent work also
uses their job IDs. Do not change their node allocation to permit
multiple nodes while their old shared-memory-only runtime is in place.
A safe migration needs replacement jobs and reconnection of every
dependent analysis, including work submitted separately. The test did
not modify those jobs.
