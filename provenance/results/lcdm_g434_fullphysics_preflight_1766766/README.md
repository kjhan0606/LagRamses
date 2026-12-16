# Failed eight-rank LCDM full-physics first-step test

Grammar job 1766766 failed after 3 minutes 28 seconds with Slurm exit
code 9:0. The job stopped before a completed first step. No full
snapshot or backup was written. The run directory and its complete
log remain under `/gpfs/kjhan/RAR_QUMOND/runs/`.

The input enables standard gravity, gas, CDM, cooling, stellar
channels, natural sink creation and AGN feedback. The QUMOND build
was reused in its standard-gravity path. The first seed and feedback
were not tested. Input setup reached the sink creation routine with
75,559,226 CDM particles and no sinks. The diagnostic reported no
nonfinite gas values before the failure.

The sink routine collects particle linked lists from the finest levels
through level 1 before rebuilding the tree. On the rebuild, rank 5 in
zero-based MPI numbering had 22,704,836 free slots and received
66,264,062 particles. The code reported its one-based rank as 6. The
process aborted at the particle-capacity check. The seven individual
incoming counts are recorded in the log. The root-level migration
concentrates the distributed CDM population on one owner. Merely
raising all ranks' capacity would leave the scaling and memory cost
unresolved. The report does not establish whether later sink evolution
or black-hole feedback is correct.

A one-rank first-step test avoids the inter-rank concentration and
requests explicit capacity for 100 million particles and 18 million
AMR grids. The earlier initialization reported roughly 10.8 million
grids, before subsequent evolution. The single-rank test does not
validate MPI or prove that the final memory budget is adequate. A
multi-rank production calculation still requires a validated solution
for the sink tree rebuild.

The QUMOND and LCDM stellar and AGN switches match, but their birth
selection does not. LCDM uses an initial-level-12 mask and the QUMOND
zoom has no equivalent birth mask. The active QUMOND fresh-seed mode
also permits at most one sink. Equal switches therefore do not imply
equivalent galaxy-scale feedback models. The QUMOND level-tag tracer
is a mass-weighted initial-level proxy and cannot generally be used as
an exact binary L12 mass fraction after mixing.

The archived `inputs.sha256` records the original run and includes the
original binary. The separate local `artifacts.sha256` verifies only
this compact failure record.
