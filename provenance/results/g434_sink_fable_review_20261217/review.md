# Fable review: sink tree rebuild order (G434, job 1766766)

**Verdict:** the diagnosis is established, but the evidence is not yet sufficient to recommend the candidate exactly as written. A three-call variant (`make`, `kill`, `virtual`, `kill` below `levelmin`) is the limited patch I would recommend instead.

**Basis:** I reviewed only the four excerpts in your message. This session has no file tools, so I could not open the plan document or the bodies of `make_tree_fine`, `kill_tree_fine`, `virtual_tree_fine`, `kjhan_create_cloud` or `grow_particle_bundle`. Claims about those rest on stock RAMSES semantics and are marked as such.

## Q-GOAL

The change advances the goal, with one correctness gap and one scope gap.

**Diagnosis (confirmed by the numbers).**
- `merge_tree_fine` gathers every rank's particles into its local copy of the level-1 grid, including reception grids (`sink_particle` 70–74; `particle_tree` 834–839, 850).
- On seven of eight ranks that level-1 grid is a reception grid. The rebuild then calls `virtual_tree_fine(1)` before `kill_tree_fine(1)` (`sink_particle` 105–111), so each non-owner ships its whole particle set to the level-1 owner.
- 75,559,226 − 66,264,062 = 9,295,164, which is about one rank's share (1/8 would be 9,444,903). The receiver was short by 43,559,226 slots.
- This needs no sinks at all. It is an O(N_total) single-rank funnel on every coarse step, so it is a scalability blocker in its own right.

**Correctness gap in the candidate.**
- With `make`, `kill`, `virtual`, a particle received at level L < `levelmin` arrives after `kill_tree_fine(L)` has run. Nothing later descends it: the final loop only merges down to `levelmin` (`sink_particle` 144–147).
- Such a particle would sit below `levelmin`, unmoved and undeposited, until the next `create_sink`. That is a silent mass and momentum defect.
- The `init_tree` precedent (`particle_tree` 158–162) does not transfer. There, every particle is in its own domain. Here, clouds have just been recreated and sinks moved or merged (`sink_particle` 87–98).
- The candidate is safe only if every particle on a rank lies inside a locally present `levelmin` grid at rebuild time. That roughly means cloud radius plus merger displacement stays within the `levelmin` ghost layer; I have not seen the cloud radius parameter.
- The comment at `sink_particle` 107–108 records that the kill-then-receive order already stranded clouds "on coarse MPI levels". The plan must say at which levels and whether the cause was QUMOND-specific. If it was below `levelmin` and generic, the candidate reintroduces it.

**Recommended limited patch.** Below `levelmin`, use `make_tree_fine`, `kill_tree_fine`, `virtual_tree_fine`, `kill_tree_fine`.
- The first kill descends the bulk locally, so only the residual is sent and the funnel disappears.
- The second kill descends what was received, as the current order does.
- By my reasoning the end state is never worse than the current order: a particle left at L is in a cell where the level-L owner has no local child, and the current order strands it there too.
- The second pass sees only the residual, so its cost is negligible.

**Scope gap.** The QUMOND path keeps the funnel. That is tolerable while the QUMOND arm is baryon-only with few particles, but the two arms then run different tree code and QUMOND will hit the same wall at scale. If the variant passes on LCDM, apply it to all paths below `levelmin` as a follow-up and drop the gravity-model branch.

**Points examined.**

| Topic | Finding |
|---|---|
| MPI collectives | Safe if the branch predicate uses only rank-uniform scalars (`ilevel`, `levelmin`, `qh_*`), so every rank makes the same calls per level. Use the same predicate as lines 46 and 48. |
| Local/global mismatch | `numbp_free_tot` is reduced at `particle_tree` 1098, but the decision at 1100–1104 is rank-local. `grow_particle_bundle` must contain no collective. This is separate from the patch but worth checking. |
| Empty or newly seeded sinks | No extra exposure. The `nsink==0` case exercises the pure tree path and is the cleanest test. |
| Multiple sinks, merger, boundary crossing | These matter only through the invariant above. A sink near a domain boundary is the risk case. |
| Canonical map and Bondi | Unaffected. The refresh at `sink_particle` 117 follows the rebuild in either order. |
| Mass and momentum | The rebuild does no arithmetic. The only failure modes are loss, duplication or stranding. |
| Restart | The stored state should be unchanged and restart already uses the kill-then-virtual order in `init_tree`. Local slot order will differ, so compare by particle id. |
| Child grids | Not verified. Whether a level-L owner always holds the child grid for each of its cells depends on the reception-grid construction, which I could not read. |

## Q-LEAN

Three runs, all using the existing census hooks at `sink_particle` 101 and 113:

1. **Failing case rerun.** Run G434 on 8 ranks through the first `create_sink`. Pass criteria:
   - level-1 migration is near zero and peak slot use stays near the pre-rebuild value;
   - global particle count, Σm and Σmv are identical before and after the rebuild;
   - the all-rank count of particles resident below `levelmin` after the rebuild is zero (keep this as a permanent fatal check);
   - no particles remain in reception grids at or above `levelmin`.
2. **Old versus new on a reduced case.** Use 8 ranks at a particle count where the old order fits. Include two existing sinks with one beside a domain boundary, and an open seed window so one sink is created. After one coarse step, the id-sorted particle table (x, v, m, level, rank) and the sink table must match exactly.
3. **Restart.** Continue run 2 from its output for one more step and compare with the uninterrupted run.

The single-rank run in progress is a serial regression only, since it does not exercise the MPI exchange.
