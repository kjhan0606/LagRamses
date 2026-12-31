# Initialization-only QUMOND load balance for G451 L13

In the capacity retry the QUMOND reader needed 7,996,595 grids
on one rank before it could finish level 13. A diagnostic with
load balancing enabled reached 30,650,861 level-13 grids across
all ranks. It then hit the synchronized QUMOND guard against
runtime load remapping. The saved
[guard output](runtime_remap_rejection.txt) identifies the
point of failure.

Build 1914857 recompiled the initial refinement object and
verified the unchanged objects against the original QUMOND
build. It linked successfully. The new switch requests load
balancing while the GRAFIC hierarchy is constructed. QUMOND
still uses nremap = 0 during evolution. The stored
[binary digests](binary.sha256) identify the compiled outputs
on Grammar.

The [Slurm registration](jobs.txt) ties the first QUMOND step
1914869 to the verified build and the updated initial capacity.
Job 1914870 waits for both that step and the ΛCDM step 1914693.
The subsequent registrars carry the L13 pair through the
matched epochs and schedule the stellar and enclosed CDM
analysis when the redshift-49 pair becomes available.
