# Fable follow-up on the sink-tree MPI rebuild

The user authorized sending source excerpts and Grammar diagnostics to
Claude. The read-only `claude` request selected `claude-fable-5-2`,
disabled tools, and returned exit status zero. The complete unedited
answer is [review.md](review.md). The request is preserved in
`provenance/g434_sink_mpi_fable_followup_2026-12-17.md`.

The review withdraws the original suggestion to call the unmodified
`kill_tree_fine` twice. That routine clears the next-level lists on
each call. The replacement candidate keeps the old routine's external
signature and reset behavior, and adds an explicit append-only descent
for the second call. The proposed order below `levelmin` for the native
standard-gravity path is make, reset-and-descend, MPI exchange, and
append-and-descend. The current QUMOND path and finer-level order remain
unchanged. The reviewer supports an isolated implementation subject to
source checks and MPI validation, not a production release.

The reviewer did not see several MPI routines. Direct source inspection
confirmed `fill_comm` removes the sent particles from their old lists
and returns their slots, while `empty_comm` allocates slots and appends
to the receiving grid. Other assumptions remain to be tested, including
local/virtual grid aliasing, grid ownership, sink cloud boundary crossing,
restart, and memory. Both generic and fast descent use `add_list`, but
that observation alone does not prove the full parallel algorithm.

Required evidence includes unique and reachable CDM and stellar IDs,
valid linked lists and residence levels, no stale reception entries,
seed and cloud bookkeeping, and mass and momentum inventories. The
actual Group 434 input must pass after a small multi-rank fixture. The
one-rank Group 434 run cannot validate the MPI fix. No solver source
was changed by the review itself.
