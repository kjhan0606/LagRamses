# Code implementation and structure audit — G434 sink MPI tree append rebuild

Reviewed from the text in your message only, as instructed. I did not open the tree and did not build or run anything; every statement about unshown code is marked as an assumption. Assumption set is collected in §6.

---

## Q-GOAL — alignment with the ΛCDM vs QUMOND comparison

**Aligned, and correctly scoped.** The change is on the critical path for the ΛCDM arm: sink clouds must reach an owner's grid at or above `levelmin` before deposition, and the level-1 funnel blocks that at G434 resolution. The implementation touches only `create_sink`'s rebuild loop and is additionally restricted to `ilevel<levelmin`, so no level at or above `levelmin` changes order, and the QUMOND composite sink path is excluded by the `.not.use_mond.and..not.qh_sink_sources` guard. Nothing here expands into RT or dust, which are outside this comparison.

Two tightenings over Fable's design deserve credit: the `ilevel<levelmin` condition makes Fable's "transition at `levelmin`" argument a code invariant rather than a reasoning step, and the rank-consensus reduction catches per-rank divergence that a namelist read could not.

**Constraints on scientific claims:**

1. **Nothing here supports a production ΛCDM result yet.** The diff contains none of Fable's three required 8-rank runs and none of its five `after_rebuild` checks. The only test is single-rank and hand-wires the arrival state, so it exercises the append *semantics* and not the rebuild *ordering*, `virtual_tree_fine`, `fill_comm`, or `empty_comm`. Fable's own framing applies verbatim: a single-rank run "exercises none of the exchange and counts only as a serial regression."
2. **Provenance gap (see F2).** Because the control is an environment variable, a run made with the new order is not reconstructible from the archived effective inputs. For a comparison paper this must be closed before any production ΛCDM run.
3. **Even when the runs pass, the claim is bounded** to "the rebuild re-homes particles without loss under the new order," not to accretion or feedback correctness. Fable's own stop condition stands: if any particle sits below `levelmin` under *either* order in run 2, that is a tree-completeness or periodic-wrap defect this split does not address.

---

## Q-LEAN — instrumentation and gates

**The diff is lean and I am not asking for more machinery.** ~35 lines of ordering, ~30 of consensus, one 96-line unit test, no new harness, no benchmark program, no new gate. Fable's checks 1–3 belong at the *existing* `rar_sink_cloud_census('after_rebuild')` call, not in anything new; check 4 (exact gathered table) should stay a test-run-only diagnostic and must not become permanent. Two extra `ALLREDUCE`s per `create_sink` call need no micro-optimization.

Explicitly **not** worth doing: a reception-list validator module, a tree-invariant framework, per-level timing instrumentation beyond what `t_tree_rebuild` already gives, or re-opening the already-approved sink design.

The necessary correctness work is small and almost all of it is reuse: the four test additions in §4 (~30 lines total, same file), running the existing test with `OMP_NUM_THREADS>1` (zero new code), the three checks at the existing census, and Fable's runs 1–3.

---

## Findings

### Must fix before any multi-rank run

**F1 — Conditional collective: deadlock class.** The `MPI_ALLREDUCE` pair sits *inside* `if(.not.use_mond.and..not.qh_sink_sources)`. If those two flags are ever not rank-uniform, some ranks call the reduction and others do not, and `create_sink` hangs. Fable's requirement was that the new branch "depend only on rank-uniform scalars"; the branch predicate does, but the *collective* is now guarded by two module variables whose uniformity is assumed, not enforced.

Fix: compute `tree_mode`, reduce it, and validate **unconditionally**, then apply the physics guard to `tree_append_experiment` afterward. Same line count, removes the class.

Worth recording that branch divergence *in the level loop* is not itself a deadlock: `virtual_tree_fine(ilevel)` is called exactly once per level on both paths and `kill_tree_fine` contains no collectives (Fable, assumed), so divergence there corrupts tree state without hanging. The hang risk is confined to F1.

**F2 — Env var instead of the namelist logical Fable specified.** Deviation from the reviewed design. Consequences:

- The setting is absent from the namelist echo written with the outputs, so the run's effective inputs do not record which ordering produced them. AGENTS.md retention requires effective inputs be retained; a shell variable is not one.
- The rank-1 print `RAR_SINK_TREE_APPEND_REBUILD_V1` only fires in the **on** case, so a log cannot distinguish "old order" from "binary predating the feature."
- Env propagation is launcher-dependent (`srun` exports by default; several `mpirun` builds need `-x`). The consensus check turns that into a clean abort rather than silent divergence, which is the right mitigation and better than a namelist read would give — but it does not fix the provenance half.

Minimum acceptable: have the launcher write the variable into the run's `OWNER.txt`/effective-inputs record and print the **off** case too. Preferred: move to a namelist logical and keep the consensus reduction on the namelist value.

### Should fix

**F3 — Untested abort path.** The consensus logic is the newest and most failure-prone code in the diff and has no coverage at all. An abort path that does not work is worse than none. One of the 8-rank runs should set the variable on a rank subset via a wrapper and confirm `clean_stop` fires on all ranks. Verify also that `clean_stop` on a subset-triggered path does not itself hang.

**F4 — Silent ignore on the QUMOND arm.** With `use_mond` or `qh_sink_sources` true, a set-but-malformed variable is neither parsed nor reported. A user who sets `=1` on a QUMOND run gets the old path with no notice. Given how much of AGENTS.md is about not conflating the two arms, add a rank-1 line saying the option was ignored.

**F5 — `verbose` output now ambiguous.** `111 format('   Entering kill_tree_fine for level ',I2)` is emitted by both the reset and the append call, so a verbose log shows each sub-`levelmin` level twice with no distinguishing mark — in the exact logs being used to diagnose G434. Append a mode tag.

**F6 — Lost rationale comment.** The deleted comment ("Receiving after `kill_tree_fine` stranded incoming clouds on coarse MPI levels") recorded *why* the established order puts `virtual_tree_fine` first. Its replacement in the else branch says only "Preserve the established path." That rationale is what stops a future worker from reverting a hard-won fix; restore it on the else branch.

**F7 — `kill_tree_fine_append` is an unguarded public external symbol.** Fable's condition "the append wrapper must never be called without the reset call at the same level" is enforced only by the single call site and a comment. With an implicit interface, any future caller can violate it silently. A cheap guard: have the impl record the last level it reset (module-private) and `error stop` if an append arrives for a level that was not just reset. Optional — the comment may be enough if you accept the single-call-site constraint; flagging because the failure mode is silent mass loss, which is what this whole exercise is about.

### Nits

- Two reductions where one 2-element reduce (or `MAX` of `(tree_mode, -tree_mode)`) would do. Negligible cost; mentioned only so it is not mistaken for an oversight.
- `trim(tree_env)` without `adjustl`: `RAR_SINK_TREE_APPEND_REBUILD=" 1"` aborts the run. Fail-loud is defensible — just be aware leading whitespace is fatal, not off.
- `RAR_SINK_TREE_APPEND_REBUILD_V1` prints on every `create_sink` call. Fine as a per-step provenance marker; noisy if `create_sink` runs per fine step.
- Symbol renaming to `__particle_tree_descend_mod_MOD_kill_tree_fine_impl` will break any profiler or timing script keyed on the old symbol name.

### Correct as written

The ordering and reset placement check out on the shown code. At iteration `L` the reset targets `L+1`, into which nothing has been inserted yet in this rebuild (insertions into `L+1` originate only at iteration `L`), so Fable's "exactly one reset per level precedes all insertions" holds. At `L = levelmin-1` the append fills `levelmin`; iteration `levelmin` takes the else branch and resets `levelmin+1`, still empty. The early return `if(numbtot(1,ilevel+1)==0)return` precedes the reset on both calls and uses a value neither `make_tree_fine` nor `virtual_tree_fine` modifies, so both calls take the same branch and the skipped reset is harmless (no grids exist to reset). `levelmin==1` degenerates cleanly to the old path; `levelmin==2` benefits at one level only.

The consensus comparison `if(tree_min<0.or.tree_min/=tree_max)` is logically complete: malformed on any rank → min −1; 0/1 disagreement → min 0, max 1; all-zero and all-one pass. `get_environment_variable` status handling is correct against the standard — status 1 (unset) and 2 (unsupported) fall through to off, status −1 (truncated, i.e. >32 chars) is fatal, blank value is off. `tree_min`/`tree_max` are assigned on the `WITHOUTMPI` path, so no uninitialized read.

Fable's Fortran-interface conditions are met exactly: impl in a module so `reset_children` is compiler-checked, both wrappers external with the original signature, argument mandatory rather than optional, threadprivate commons moved wholesale so layout is identical and declared only in the implementation.

---

## Differences from the reviewed design

| Fable's condition | Status in this diff |
|---|---|
| Impl in a module, external wrappers, mandatory argument, no optional through implicit interface | **Met exactly** |
| Threadprivate commons only in impl, identical layout | **Met** (wholesale move) |
| Both orders from one binary, default old | **Met** |
| New branch depends only on rank-uniform scalars | Met for the branch; **violated for the collective** (F1) |
| Namelist logical selecting the order | **Deviated** → environment variable (F2) |
| Verify `fill_comm`, `empty_comm`, `make_tree_fine`, `merge_tree_fine`, list aliasing, child completeness, periodic wrap, canonical map, cloud ids, `grow_particle_bundle` in source **before building** | **No evidence in the diff that any of the ten were checked** |
| Checks 1–3 permanent at `after_rebuild`; 4–5 in test runs | **None added** |
| Runs 1–3, 8 ranks | **None present** |
| (not asked) restrict to `ilevel<levelmin` | **Added — improvement** |

The ten source checks are the load-bearing gap. Fable was explicit that `fill_comm` removing each sent particle from its reception list is the difference between this working and *duplicating* particles; nothing in the diff shows that was confirmed.

---

## The unit test

Its most valuable property is the `mode=0,1` loop covering both the generic `add_list` path and the fast-relink path — that is the right axis and it is cheap. Beyond that it is narrow, and I would not describe it as testing the rebuild.

**What it does not reach:** no MPI, no `reception` grids populated (so the reset's reception loop is a no-op and the aliasing concern is untouched), one OpenMP thread (so the race Fable flagged in the 547–579 loop is uncovered), and the arrival state is hand-wired into `headp(1)/tailp(1)` rather than produced by `virtual_tree_fine`.

**The most important missing case** is cheap and directly tests a claim Fable had to argue rather than verify: the append pass over a parent holding **leftovers plus arrivals**. The test constructs the parent by overwriting `headp(1)=2`, so by construction it can never have leftovers. Add a particle in an unrefined cell (`son=0`) that survives the first descent, then append arrivals and assert the leftover appears exactly once at the right position. ~10 lines.

**Second missing case:** a populated `reception(1,2)` grid, asserting the reset clears it and the append does not. ~8 lines.

**Two brittleness notes.** The test allocates only `xp`, `headp`, `tailp`, `numbp`, `nextp`, `prevp` — no `mp`, `vp`, `levelp`, `idp`. It therefore encodes an assumption that the descent body touches none of those; any future change that reads `levelp` turns this into a segfault rather than a legible failure. And `assert_list('parent after first descent',1,(/0/),0)` requires `tailp(1)==0` on an emptied list — if `remove_list` leaves `tailp` stale (common in stock RAMSES), this assertion fails for a reason unrelated to the change under test.

**Build integration:** the diff adds no Makefile, CMake, or runner change for `tests/load_balance/test_particle_tree_append.f90`. Unless that directory has `test_*.f90` auto-discovery, the test is not compiled by anything. Please confirm.

The `sum(numbp)/=3` assertion deliberately orphans the pre-seeded particle 4 to show the reset discards stale lists. That is the correct contrast, but it is only safe in the real code because all particles were merged to level 1 before the loop — an assumption the test does not state or check. Worth a comment so a later reader does not take it as proof of orphan-safety.

---

## Assumptions

1. `kill_tree_fine_impl`'s unshown body (lines ~520–632) does not assign to `ilevel` — otherwise the added `intent(in)` is a compile error. A build settles this.
2. `use_mond` and `qh_sink_sources` are namelist-set, rank-uniform, and visible through the modules `create_sink` already uses. Non-visibility is a compile error; non-uniformity is F1.
3. `create_sink` already has `include 'mpif.h'` or `use mpi` in scope under `#ifndef WITHOUTMPI` (it declares `info` and does MPI elsewhere).
4. All particles are merged to level 1 before the rebuild loop (a `merge_tree_fine` descending pass), making the reset of levels ≥2 safe. This precondition is unchanged from the current code.
5. `kill_tree_fine` contains no MPI collectives and `virtual_tree_fine`'s only early return uses the global `numbtot` (both from Fable, from stock semantics).
6. `virtual_tree_fine(L)` delivers arrivals into the owner's `active(L)` grids, so the append pass finds them there.
7. `numbtot` is not modified by `make_tree_fine` or `virtual_tree_fine`.
8. In the test, `icell_of(1,i) = ncoarse + (i-1)*ngridmax + 1` with `ncoarse=0`, `ndim=3`, and x-fastest cell ordering so that x=0.75 lands in cell 2 → grid 3; `active`/`reception` are allocatable arrays of the communicator type; `numbtot`'s first extent is never indexed beyond 1 by the impl.
9. The diff hunks truncate context, so I cannot see whether an `!$omp parallel do` precedes the `do icpu` reception-reset loop or how the moved body is indented inside the new `if(reset_children)`.
10. `error stop` with both integer and character arguments is accepted by the build's compiler (F2008; gfortran ≥5, ifort ≥16).

---

## Recommendation

**Not production-valid, consistent with how you labelled it.** The structure is sound and faithful to Fable's interface requirements, and the ordering logic holds on the shown code. Before any multi-rank run: fix F1. Before any ΛCDM result: fix F2 and complete the ten source checks Fable made conditions, then Fable's runs 1–3 with checks 1–3 wired into the existing `after_rebuild` census. F3–F7 and the two test additions are worth doing in the same pass; everything under Nits can be ignored.

One procedural note: you scoped this as a text-only review, and I kept to that. Several of Fable's ten source conditions and most of my assumptions 1–8 could be closed by reading this worktree directly — say the word if you want that done.
