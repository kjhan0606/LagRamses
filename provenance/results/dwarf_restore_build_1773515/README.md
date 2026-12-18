# Distributed restart of the 512³ dwarf selection parent

The original parent 1756863 runs on 32 ranks. Output 00001 is an
intermediate checkpoint at a = 0.36907. Output 00002 has a = 0.49443
at coarse step 1224. Neither can seed a redshift-zero catalogue.

On 32 ranks the original reader replicated all grids on each rank
and exhausted the free list at level 8 (1768636). The original 24-rank
reader assigned 229376 of 262144 level-7 grids to the first rank,
then exhausted its free list at level 8 (1773459). We stopped that
failed diagnostic after the explicit error. The original parent was
untouched. In a periodic 3D box with one coarse cell, the Hilbert
coordinate uses nlevelmax+1 bits per axis. The histogram must span
the full key space. The patch changes this range in the distributed
path only. It does not make the old replicated path scalable.

Two trial relinks did not reproduce the reference text section. We
discarded those builds. A fresh build first lacked a timing source
and then exceeded the 8 GiB compiler budget. Grammar 1773515 compiled
all units from fd43ea8e with the single patch in extent.patch under
a 64 GiB allocation. The full manifest passed on Grammar. The compact
archive omits build.log, source tree, objects and executable.

Job 1773516 must restore output 00002 and match the reference energy
diagnostics before using the continuation. Check the job state and
the run directory for COMPLETE and gate.json. The build itself does
not verify a restart. The continuation requires the original run to
be terminal and the checkpoint to match the verified one. Recheck
the newest checkpoint if another runtime output appears. The old
catalogue queue expects output 00001 and cannot serve this chain.
