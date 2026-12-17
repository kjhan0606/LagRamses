Read-only review of the attached excerpts. I did not run anything, build anything, or read the repository; all statements below are from the diff and the posted JSON.

## Q-GOAL — alignment with the approved ΛCDM vs QUMOND programme

Aligned, with one caveat. Sink particles are the carrier for the approved AGN-feedback physics, and `create_sink`'s cloud creation plus tree rebuild is the exact place where particle-list corruption or slot loss would silently poison the ΛCDM arm. Verifying that the rebuild neither loses, duplicates, nor perturbs live particles is a prerequisite for that physics, not a detour. The fixture being CDM+gas rather than QUMOND is correct: the particle tree is gravity-model-independent, so there is nothing to gain from spending a QUMOND solve here. Nothing in the diff touches dust or ray tracing.

Caveat: this is diagnostic scaffolding, not physics. It earns its place only if it terminates in a decision about `RAR_SINK_TREE_APPEND_REBEUILD`/`..._REBUILD` becoming the default (or being dropped), rather than persisting as a standing verification apparatus. The diff does not contain that decision or a path to it.

Per the project's audit cadence, this is a bounded fix plus regression instrumentation within an already-reviewed design — it does not trigger a new plan review.

## Q-LEAN — unnecessary gates and instrumentation

1. **Unrelated ledgers in the sbatch.** The job exports `RAR_COOLING_FRW_INTEGRAL`, `RAR_COOLING_LEVEL_SUMMARY`, `RAR_AMR_MAP_DIAGNOSTICS`, `RAR_STELLAR_BIRTH_LEDGER`, `RAR_STELLAR_COMMIT_LEDGER`, `RAR_GLOBAL_INVENTORY`, `RAR_SINK_POSITION_LEDGER`, `RAR_SINK_ACCRETION_LEDGER`, `RAR_AGN_COMMIT_LEDGER`. None are read by `analyze.py`. They add output, runtime, and — worse — additional abort paths unrelated to the question being asked, so a failure of this job no longer isolates the tree. Trim to `RAR_SINK_TREE_AUDIT` plus whatever the `grep -Fq` log assertions genuinely need.
2. **The 4-case matrix (1/8 ranks × old/new) is minimal and justified.** Keep it.
3. **Two COMPLETE vocabulary items added** (`SINK_TREE_SMALL_FIXTURE_AUDIT_VERIFIED_NOT_PRODUCTION`, `SINK_TREE_REANALYSIS_VERIFIED_NOT_PRODUCTION`). Acceptable; the "NOT_PRODUCTION" suffix is the right signal.
4. **The reanalysis job exists only because the analyzer changed after the run.** Reasonable as provenance, but it leaves two summaries for one dataset (see F1/F9). Do not grow this into a standing re-analysis step.
5. **Do not add the obvious "missing" assertions as new gates** (Hilbert-domain ownership, `levelp` consistency). The cheaper and more valuable move is to widen the *recorded fields* (F3), which costs no new job and closes the real gap.

## Findings

### F1 (high) — the posted results do not come from the attached analyzer
`g434_sink_tree_audit.py` prints `{'cases', 'old_new_comparisons', 'limitations'}` with exactly two limitation strings, and each case entry carries `below_levelmin_or_reception`. The posted JSON has **no `old_new_comparisons` key**, no `below_levelmin_or_reception` field, and three limitations including `"No assertion yet on minimum residence level or reception ownership."` — a statement the attached script contradicts. The posted output is therefore from a pre-diff analyzer, which is consistent with `g434_sink_tree_reanalysis.sbatch` re-running the new analyzer over the already-finished run `g434_sink_tree_audit_1766855`.

Consequence: the level-min/own-list assertion and the entire old-vs-new value comparison are **unverified by the evidence shown**. Any write-up must not claim "old and new ordering agree" on the basis of this JSON. The `exact_before_after: true` entries and the per-type counts are supported; nothing else new is.

### F2 (high) — the old/new comparison cannot fail
`particles()`/`diffs`/`comparisons` only *record* `max_abs_position_code`, `max_abs_velocity_code`, `max_abs_mass_code` and `exact_multiset_match_all_types`. Only `set(a)!=set(b)` raises. A run where the two orderings produced different coordinates would still exit 0, the sbatch would still write `COMPLETE`, and the discrepancy would sit inside a JSON field nobody asserts on. Since `exact_multiset_match_all_types` is already computed and is the strongest available statement (it includes cloud particles, bitwise), assert it, or assert `max(diffs)==0.0`.

### F3 (high) — the recorded particle state is too narrow for the claim
Only `xp`, `vp`, `mp`, `idp`, `ptypep` are transferred. Not recorded: `partp` (the cloud→sink linkage), `levelp`, `tp`, `zp`, `mp0`. A rebuild that scrambled cloud-to-sink pointers or zeroed metallicity would pass `exact_before_after` and would pass the old/new multiset comparison. Given that the programme's scope is AGN feedback *and* metal enrichment, and that the code under test is sink-cloud handling, `partp` and `zp` are the two fields most worth having and are the two absent. Adding them is four more `transfer` slots and a format-width bump — far cheaper than any new job.

### F4 (medium) — `transfer` is silently wrong in a single-precision build
`bits(k)=transfer(xp(part,k),0_i8b)` assumes `dp` is 8 bytes. RAMSES sets `dp` from `NPRE`; with `-DNPRE=4` the transfer pads a 4-byte real into a 64-bit integer with undefined high bits, and `struct.unpack('=d', struct.pack('=q', b))` then decodes nonsense. The failure mode is a spurious before/after or old/new mismatch (false failure) with unintelligible numbers. The stated fixture is double precision so this is latent, but it is a one-line fix: guard on `storage_size(xp(1,1))/=64` (abort with a clear message) or transfer `real(xp(part,k),kind=8)`.

### F5 (medium) — NaN masking and a vacuous-zero path in the comparison
`max((abs(a[k][i]-b[k][i]) for k in a), default=0.)` drops NaN unless it happens to be the first item, so NaN-contaminated coordinates can report `max_abs_position_code: 0.0`. Separately, if `particles()` ever returns an empty dict the `default=0.` yields a clean-looking zero with `dm_star_count: 0`. There is no assertion that `dm_star_count` equals the expected 960 + N_star. Use an explicit non-NaN check and assert the expected count.

The bitwise multiset path (`Counter` over `(ident, kind, *bits)`) does *not* have this problem — it compares bit patterns, so NaN==NaN is handled exactly. That is another reason to make `exact_multiset_match_all_types` the asserted quantity (F2).

### F6 (medium) — the `before`-stage `lev>1` skip hardcodes the caller's merge depth
`if(stage=='before'.and.lev>1)cycle` is coupled to `create_sink`'s merge loop bottoming out at level 1. If that loop is ever changed to stop at `levelmin`, the before stage scans an empty level and `listed` collapses. This fails loudly (`listed+nfree!=capacity` in Python), which is the right behaviour, but the coupling is invisible from either file. Record the merge floor in the `S` record, or derive the scanned level from the caller rather than literal `1`.

A related assumption: the skip is level-based, not CPU-based, so level-1 entries of `headl(cpu/=myid, 1)` are walked during `before`. The empirical `errors=0` covers this for the fixture; it is an assumption, not a proof, since the whole reason for the skip is that stale heads demonstrably exist elsewhere in the structure.

### F7 (medium) — provenance allows binary revision ≠ script revision
The sbatch records `smoke_revision` and `build_revision` into `revisions.txt` but never asserts they match, and the build gate is only `grep -Fxq SINK_APPEND_BUILD_AND_UNIT_VERIFIED COMPLETE` plus the artifact hashes. A binary predating `rar_sink_tree_audit` would fail loudly (no per-rank files → `expected N per-rank files, got 0`), so this is not a false-pass route, but a binary from a *different* post-audit commit would be accepted with no diagnostic. Add `test "$(cat "$build/revision.txt")" = "$revision"` or state in the record why divergence is permitted.

### F8 (medium) — the stated inference is broader than the checks
Three claims need tightening before they appear in any provenance note:

- `owner!=rank_from_name` establishes "this particle is in *my own* grid list, not a reception list." It does **not** establish that this rank is the correct Hilbert-domain owner. "Reception ownership" is still unasserted.
- `lev<levelmin` rules out residence *below* levelmin. It does not check that a particle sits at the level of the leaf cell containing it; a particle stranded at `levelmin` under refinement passes.
- The old/new comparison pairs `r1_old↔r1_new` and `r8_old↔r8_new` only. There is **no 1-vs-8 comparison**, which is the configuration most likely to expose an ordering-dependent MPI defect. (Bitwise 1-vs-8 equality is not generally guaranteed once reductions enter, but at this pre-rebuild point in the first step it is a reasonable thing to at least measure.)

### F9 (low) — two summaries, one dataset
`g434_sink_tree_audit_1766855/audit_summary.json` is hashed into that run's `artifacts.sha256` and its `COMPLETE` marker still vouches for it, while the reanalysis produces a different `summary.json` under a different revision. Nothing records that the latter supersedes the former. Write a pointer in the reanalysis directory naming the superseded file and the analyzer revision gap.

### F10 (low) — normal-run exposure
Both new call sites return after one `get_environment_variable` per `create_sink` invocation (two per step) — negligible, but inconsistent with caching in a `logical,save` the way a per-step gate normally would. More substantively, the `npartmax>1000000` guard aborts **mid-step, after cloud creation has already run**, if the variable is set in a production run. The fail-closed choice is right; the timing is not. A startup-time check costs nothing and turns a mid-step `MPI_ABORT` into a clean refusal to launch.

### F11 (low) — minor code notes
- `[[ $mode == new ]] && export RAR_SINK_TREE_APPEND_REBUILD=1` under `set -Eeuo pipefail`: safe here because commands follow in the loop body and `[[ ]]` is exempt as a non-final `&&` operand (so no spurious `touch FAILED` either). It becomes a live bug the moment it is the last statement of a body or function. Prefer an explicit `if`.
- The `count==1` filter in `particles()` is dead code: duplicate type-0/1 IDs already raise upstream.
- `python3 -EB` leaves the script directory and cwd on `sys.path`; `-I` would be the consistent choice, though both directories are freshly created and controlled here.
- `sha256sum ... ic*/ic_*` silently omits any file in `ic3/`/`ic4/` not matching `ic_*`.
- `records[...]`/`summaries[...]` are `defaultdict` reads inside the verification loop, so a missing stage materialises an empty entry rather than raising a `KeyError`; the explicit rank-set and count checks catch it, but an explicit `in` test would read better.

## What the code gets right

Worth stating, because these are the parts that carry the result: every list walk is bounded by its declared count (`do j=1,numbp(grid)`, `do j=1,numbp_free`), so a cyclic or corrupted list cannot hang the audit — it gets counted and reported. `listed + numbp_free == npartmax` is a genuine slot-conservation invariant and is the single strongest check in the set. The bit-level transfer makes the before/after comparison exact and endianness-safe (native pack and unpack on both sides), and correctly handles NaN and signed zero where a float comparison would not. Cloud particles are included in the multiset despite non-unique IDs, with uniqueness asserted only for types 0 and 1 — the right division. A repeated rank summary, a missing stage, a wrong file count, or a malformed record all raise rather than degrade. The `prevp`/`tailp`/terminator checks correctly tolerate the documented `remove_free` head-`prevp` staleness while keeping forward reachability and free/live overlap decisive.

## Supported conclusion, stated precisely

From the shown output: in a 960 DM + ≤38 star + 2109 cloud fixture with one loaded sink, at two `create_sink` invocations during the initial step, on 1 and 8 ranks, in both ordering modes, the particle-tree rebuild preserved the multiset of `(id, type, x, v, m)` bitwise, with no list, duplicate-grid, duplicate-particle, or free-list errors, and with live-plus-free slots accounting for all of `npartmax` on every rank.

Not supported: old-vs-new agreement (F1, F2), preservation of `partp`, `levelp`, `tp`, `zp` (F3), correct domain ownership or correct residence level (F8), and anything about fresh seeding, sink merging, periodic wrap, restart, or steps beyond the first.

## Minimal recommended changes, in order

1. Re-run the reanalysis and report *that* JSON; retract any old/new claim resting on the posted output.
2. Assert `exact_multiset_match_all_types` (or `max(diffs)==0`) so the comparison can fail.
3. Add `partp`, `levelp`, `tp`, `zp` to the `P` record and widen both formats.
4. Guard `storage_size(xp)/=64`.
5. Trim the unrelated `RAR_*` ledgers from the sbatch.
6. Assert `build_revision == revision`.
7. Reword the limitations to the precise claims in F8.
