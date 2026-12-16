# Group 434 MPI sink-tree repair proposal

Status. Design for review. No solver source has been modified. The
single-rank first-step job 1766786 is independent of this proposal.
The eight-rank test 1766766 aborted before completing a first step.
The [failure record](results/lcdm_g434_fullphysics_preflight_1766766/README.md)
contains the inputs, compressed log and checksums.

## Goal and observation

The galaxy comparison needs an LCDM calculation with gas, stars,
metal enrichment, cooling and natural black-hole seeding on more than
one MPI rank. The calculation excludes dust and radiation transport.
The user selected a matched LCDM and QUMOND comparison before BIMOND
and FDM extensions. A small, validated change to the existing sink
tree path is preferable to replicating the full CDM population or
turning AGN physics off in the scientific calculation.

In job 1766766, sink creation gathered 75,559,226 CDM particles down
to level 1 before rebuilding the particle tree. During the level-1
MPI exchange, zero-based rank 5 had 22,704,836 free particle slots
and received 66,264,062. The run aborted in the capacity check.
The exchange followed `make_tree_fine`, `virtual_tree_fine`, and
`kill_tree_fine` in `create_sink`. The same code path occurs in the
base source revision `dc1f2173e99278085301d8cc63d55900778cd057`.
The exact source and build provenance still require verification for
any newly compiled executable.

## Candidate repair

The existing `init_tree` routine descends levels below `levelmin` in
the order `make_tree_fine`, `kill_tree_fine`, `virtual_tree_fine`.
A candidate applies that order only to the standard-gravity sink tree
rebuild for levels strictly below `levelmin`. The current order remains
unchanged at or above `levelmin`, and the existing QUMOND sink-source
path remains unchanged at every level. The intended effect is to route
particles to child grids before exchanging their ownership, avoiding
the temporary concentration of all CDM particles at one coarse owner.

The effect has not been demonstrated. The candidate must be rejected
if any particle is lost, duplicated, left on an invalid level, assigned
to the wrong owner, or desynchronized from a physical sink or its
sampling cloud. In particular, the previous QUMOND change fixed a cloud
migration problem by exchanging before descending. Keeping that path
unchanged does not prove the standard-gravity branch is safe. A local
high-resolution estimate, a successful Poisson solve, or the serial
run alone does not establish the required MPI invariants.

## Minimal validation linked to the scientific decision

First reproduce the original failure mechanism with a compact periodic
MPI fixture and the same sink-tree ordering. Compare one, two and eight
ranks at the same initial state. Include CDM and stars plus three cases
with no sink, a naturally created sink, and an existing sink whose
cloud crosses a rank or periodic boundary. Include an active merge case
if the candidate changes the lists visible to merging. Track each
physical particle ID, family, mass, momentum, ownership, level and
linked-list membership. Check exactly one canonical physical sink per
ID and the intended cloud count. Check gas debit, black-hole gain,
radiated mass, and AGN energy across the source transaction.

Run the existing QUMOND MPI sink, fresh-seed, and restart regressions
using the same build as the modified code. Compare source ledgers and
ownership across rank counts. Test migration across `levelmin` and
periodic boundaries and fail on particles left below the expected
level. A single tested decomposition does not prove all decompositions.
Only after the compact tests pass should the unchanged Group 434
first-step run be repeated on eight ranks. Verify the effective
namelist, FFT and multigrid convergence, inventories, temperature and
density ranges, sink and stellar counts, storage policy and absence of
snapshots. Stop on any missing or nonfinite record. Do not release a
long production run solely from compilation or a zero exit status.

The current QUMOND and LCDM birth selections differ. The QUMOND tracer
stores a mass-weighted initial level and the active fresh-sink mode
admits only one new physical sink. A successful MPI repair does not
align birth selection, remove the one-sink limit, validate evolved
stellar/AGN feedback, or establish the requested million-particle
resolution inside a formed galaxy. Those requirements remain part of
the galaxy comparison.

## Review request

The corresponding [Fable review packet](g434_sink_mpi_fable_review_request.md)
contains the proposed question and the exact source excerpts intended
for an external model review. It has not been sent. A previous request
was rejected by automatic approval review because the source excerpts
and internal run details would leave the environment for an external
service. Do not submit the packet until that disclosure is authorized.
