# Unpinned MPI placement across Grammar nodes

Grammar 1779222 completed in five seconds with exit code 0. The job
requested 80 MPI tasks and 1 GiB per CPU, with no exclusive or node-count
request. Slurm allocated three nodes and 80 CPUs. The ranks were placed
44, 16 and 20 on grammar001, grammar002 and grammar003. All 80 ranks
completed an MPI all-reduce and returned the expected sum of 3240.
`placement.txt` records every rank and host. Input and output hashes
passed verification.

The job used Intel MPI and `I_MPI_FABRICS=shm:ofi`, matching the fabric
configured for future unpinned matched-Lambda-CDM runs. It establishes
basic communication for this allocation; it does not benchmark the
production executable, prove force convergence, or establish successful
physics or restart behavior. It produced no simulation output.

Previously queued jobs keep the scripts captured at submission. In
particular, 1779077 and 1779078 still contain an explicit one-node
request and shared-memory-only MPI. Changing their allocation without
replacing their scripts is unsafe, and their existing dependents refer
to their job IDs. The successful probe does not alter those jobs.
