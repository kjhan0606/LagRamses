# Fable follow-up review: reset/append split of `kill_tree_fine` (G434)

**Verdict:** I found no counterexample to the candidate in the excerpts, and it repairs the defect in my earlier three-call sequence. I cannot establish correctness from the excerpts alone, because five routine bodies it depends on are not shown. A limited implementation in an isolated build is warranted, conditional on the source checks and tests below.

**Basis:** I reviewed only the excerpts in your message and did not open the tree. Statements about `make_tree_fine`, `fill_comm`, `empty_comm`, `merge_tree_fine` and the `kjhan_*` routines rest on stock RAMSES semantics and are marked as assumptions.

## Q-GOAL

The candidate serves the LCDM arm of the comparison. It removes the level-1 funnel without touching the QUMOND sink-source path or any level at or above `levelmin`.

**Withdrawn sequence.** You are right. Lines 497–511 zero every active and reception list at `ilevel+1` unconditionally, so a second unmodified call orphans whatever the first call descended. The orphaned slots stay allocated but unreachable, which is a silent mass loss.

**Why the candidate holds, from the code shown.**
- **Reset timing.** The reset at level L clears only level L+1. At that moment nothing live sits at L+1, because the append at L−1 writes into L. Exactly one reset per level precedes all insertions.
- **Append semantics.** `add_list` appends at the tail when `numbp>0` (lines 19–25). Both the generic `kill_tree` path and `kill_tree_grid_relink` go through `add_list`, so skipping the reset is sufficient.
- **Fast relink.** It clears the parent and re-adds every particle to a child or back to the parent. A second pass over a parent holding leftovers plus arrivals is well defined, and leftovers are simply re-tested.
- **Multi-hop descent.** A particle shipped at level L descends one level in the append pass. The reset pass at L+1 then continues it locally, and it is shipped again only if it rests in a reception grid with no local child.
- **Funnel removal.** A rank holds the ancestors of its own active grids, so its own-domain particles descend locally before each `virtual_tree_fine` and are never sent below `levelmin`. Only the residual travels.
- **End state versus the current order.** A particle left at L under the new order sits in an active grid whose owner has no local child there, and the current order strands it in the same place. The new order can only do better, assuming a local `son>0` always refers to a globally existing grid.
- **Transition at `levelmin`.** The append at `levelmin−1` fills `levelmin` grids. The unchanged `make`, `virtual`, `kill` at `levelmin` then ships reception residents and resets `levelmin+1`, which is still empty.

**What I cannot establish (verify in source before building).**

| Item | What must be true |
|---|---|
| `fill_comm` | It removes each sent particle from its reception list and frees the slot. Otherwise the append pass descends local copies of particles already sent, which duplicates them. |
| `empty_comm` | It inserts through `add_list` into `emission(icpu,L)%igrid(fp1)`, with no list reset and no fast path that overwrites `headp`. |
| `make_tree_fine` | It tolerates populated reception grids at L and does no reset of its own. |
| `merge_tree_fine` | Whether it zeroes child lists. If not, the first reset is the only thing clearing stale heads, so the append wrapper must never be called without the reset call at the same level. |
| List aliasing | The relink comment mentions "reception/active aliases", which I cannot interpret from the excerpts. Each level-L grid must appear exactly once across `active(L)` and all `reception(:,L)`. A duplicate within one list is a data race in the OpenMP loop at 547–579. |
| Child completeness | Whether the owner of a grid always holds the child of each refined cell. This is unchanged from the current order, but it decides whether anything strands below `levelmin`. |
| Periodic crossing | The bounds tests at 673–674 and 742–743 have no periodic wrap. If `kjhan_create_cloud` leaves a position outside the box, that particle fails the test at level 1 and stays there under either order. |
| Canonical map | If `kjhan_refresh_canonical_sink_map` picks the canonical particle by list position, the new tail order changes the choice. It also runs only when `bondi` is true (line 117). |
| Cloud IDs | Stock RAMSES gives every cloud particle of a sink the same negative id. If that holds here, uniqueness must be keyed on something else. |
| `grow_particle_bundle` | It contains no MPI collective, since the decision at 1100–1104 is rank-local. |

**Other topics you asked about.**
- **MPI call order.** Only `virtual_tree_fine` contains collectives, and its early return uses the global `numbtot`. The new branch must depend only on rank-uniform scalars (`ilevel`, `levelmin`, `qh_mpi`, `qh_sink_sources`), so every rank makes the same calls.
- **Fortran interface.** `kill_tree_fine` is an external procedure with an implicit interface, so it must stay external with the same signature.
  - Put the implementation in a module so `reset_children` is compiler-checked, and have both external wrappers `use` it.
  - Keep the argument mandatory. An optional argument through an implicit interface is undefined behaviour.
- **OpenMP.** Declare the threadprivate commons `/omp_ktf_ptrs/` and `/omp_ktf_thr/` only in the implementation, with identical layout. The per-call allocate and pointer setup is repeated on the second call, so no state carries over. The "children unique per parent" argument still holds for the append pass.
- **Source creation.** The standard path needs every cloud particle in an owner's grid at or above `levelmin` before deposition. Check 2 below tests exactly that.
- **Restart.** Lists are not stored, and `init_tree` rebuilds with its own kill-then-virtual order. A particle stranded or held on a non-owner at output time would be re-homed on restart, so a restart divergence is a detector for it.
- **Level check.** Define "level" as the level of the grid whose list holds the particle. `add_list` does not touch `levelp`.

## Q-LEAN

Add one namelist logical selecting the old or new order, defaulting to old, so both run from one binary. Three 8-rank MPI runs then suffice; a single-rank run exercises none of the exchange and counts only as a serial regression.

**Checks at the existing `after_rebuild` census** (the first three are cheap enough to keep as permanent fatal checks):
1. **Reachability.** Per rank, Σ`numbp` over all local grids equals `npartmax − numbp_free`. In test runs, also walk each list and confirm the count and the `prevp`/`tailp` links. This directly detects the orphaning you found.
2. **Placement.** The all-rank count of particles resident below `levelmin` is zero, and the count resident in any reception grid is zero.
3. **Count.** The global particle count is equal before and after the rebuild.
4. **Exact table (test runs only).** Gather (id or sink-and-cloud index, x, v, m, residence level, owner rank), sort, and compare. Before versus after must be identical in x, v and m, which gives mass and momentum exactly without relying on rank-order-dependent floating-point sums.
5. **Sink counts.** Per sink, the cloud count and the single canonical particle are unchanged across the rebuild.

**Runs.**
1. **G434 failing case** through the first `create_sink` with the new order. Pass if checks 1–3 hold, level-1 migration is near zero and peak slot use stays near the pre-rebuild value.
2. **Old versus new on a reduced case** where the old order fits. One setup covers all the cases:
   - two seeded sinks, one beside an MPI domain boundary and one whose cloud straddles the periodic box edge;
   - a pair placed to merge in the step;
   - an open seed window so a fresh sink forms.

   At `after_rebuild` the check-4 tables from the two orders must match exactly, since the rebuild does no arithmetic. After a full coarse step, expect roundoff-level differences from the changed deposition order, so do not require bitwise equality there.
3. **Restart** of run 2 with the new order for one more step, compared by id with the uninterrupted run at `after_rebuild`.

If run 2 shows any particle below `levelmin` under either order, stop there. That is a tree-completeness or periodic-wrap issue that the append split does not address.
