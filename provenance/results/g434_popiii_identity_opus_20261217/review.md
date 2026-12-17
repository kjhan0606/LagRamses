**Text-only audit.** Read-only reasoning over the pasted diff, the pasted identity consumer and the pasted checked reader. Nothing was compiled, read from disk, or executed; every statement below is a static argument from the pasted text, and I mark where the argument substitutes for a test you have not yet run.

**Verdict: the identity append is correct and lands the fix for the observed defect. Two required follow-ups before this is load-bearing; the negatives remain outstanding.**

## Q-GOAL — alignment with LCDM/QUMOND + feedback/metals/cooling, no dust/RT

Aligned, with modest but real priority.

- The Pop III source is the first-enrichment channel for any Z=0 start, and it feeds both `channel_snii` energy (thermal feedback) and `ejected_mass(1:11)` (metals). The LCDM-vs-QUMOND comparison is only meaningful if the feedback model is provably identical on both sides and across a restart; the identity array is the mechanism that makes that provable rather than assumed.
- The defect was real, not hypothetical: you state the Pop III-enabled and Pop III-disabled identity arrays were experimentally equal. That is the direct consequence of the `#ifdef RAR_POPIII` branch appending nothing, and it meant a non-Pop III binary could resume a Pop III-written checkpoint with a passing identity. This diff is the minimal fix for exactly that.
- Domain is consistent with the stated scope: the pre-existing `#error` excludes `SNRT`, `DUST_LIVE`, `STELLAR_RADIOACTIVE` and `USE_CUDA`, i.e. CPU thermal-only, no dust or RT.
- It buys no new physics and touches neither AGN feedback nor cooling. It is a correctness guard on an existing model, so it earns its place on cost, not on scientific return.

## Q-LEAN — instrumentation and gates

Lean. No schema growth, no new gate program.

- Code: a five-line constants include, one initialisation guard, one appended tag, and a literal→named-constant substitution. No new HDF5 attribute, dataset, hash or module; the append reuses `stellar_source_model_values`.
- Tests: one additional unit binary. I judge that justified rather than bloat — the interval-split test guards the `norm`/exponent refactor, which is the only part of this diff that could change numbers.
- Mild provenance untidiness, not instrumentation: `sha256sum "$prior_p3" >> donor_runtime.sha256` files a historical `rar_popiii.inc` hash into a file named for the donor *runtime*. Rename or split; it will confuse a later reviewer.
- Do **not** add: an identity unit test, a multi-rank identity test, or a schema version attribute. None are needed.

## Resolved against the prior review

**Finding 1 (dataset length) is closed by the pasted reader.** `hdf5_read_dataset_1d_dp_checked` tests `dims(1) /= expected_total → status = 14`, and that test precedes any `h5dread_f`. The consumer passes `expected_total = int(size(saved),i8b)` sized from the *current binary's* `values`. Therefore:

- non-Pop III binary vs. new Pop III checkpoint → `dims(1) > expected_total` → status 14 → `require_ok` → `MPI_Abort`;
- new Pop III binary vs. old 44 MB checkpoint → `dims(1) < expected_total` → status 14, **before** the read, so a rejection and not a short read returning garbage;
- old checkpoint lacking the dataset with `enabled==1` → `h5dopen_f` fails → status 10 → abort;
- old checkpoint with the attribute absent → `stored=0` → `require_ok(merge(0,1,enabled==stored))` → abort.

All four fail closed. This is a static argument from the reader's control flow; it is strong, but it is not the negative-restart evidence, which you still owe.

**Finding 2 (gating) is closed** by the `ierr=195` guard. One thing to confirm: that the caller aborts on nonzero `initialization_ierr`, and that any existing Pop III fixture namelist actually sets the user source model — a Pop III build that previously ran with it off will now abort at init. Also confirm 195 is unused elsewhere.

**MPI consensus is sound.** `require_ok` reduces `abs(local_status)` with `MPI_MAX` before deciding, so no rank aborts unilaterally. Call counts match across ranks because `writing`, `enabled` and `stored` are all rank-uniform (the last because every rank reads the same attribute), so no rank skips a collective. The write/read asymmetry — rank 1 writes the whole extent, every rank reads the whole extent — is deliberate and correct: identical overlapping hyperslab selections are legal under a collective transfer property list, and it makes the comparison genuinely per-rank.

**Exact `==` on reals is safe here.** Every bound value is either a small integer via `real(size(...),stellar_dp)` or a fixed decimal literal (`1.2d51`, `1d-7`, `1d-12`, `10d0`, `100d0`, the exponents, the tables) that rounds identically in any conforming compiler, and `H5T_NATIVE_DOUBLE` round-trips exactly. Critically, `norm` is **not** bound — correctly, since its folded value is a compiler artifact.

**Numerical equivalence of the refactor holds, with one precondition.** Each of the ten substitutions in `rar_popiii.inc` is textually value-preserving, including `norm`, whose initialisation expression substitutes to the identical sequence of operations. This holds *only* if `stellar_dp == kind(1d0)`. If `stellar_dp` were single, `max(10d0, min(100d0, X))` would previously have promoted the whole expression to double and rounded once at assignment, whereas the named constants would round to single first — a genuine silent model change. The consumer declares `real(dp),allocatable::values(:)` and passes it to `phase0_source_identity`, so the kinds must match and `dp` is double; the precondition is satisfied, but it is load-bearing and worth a comment in the constants file.

**Placement is fine.** Appended last under `#ifdef RAR_POPIII`; order only needs to be deterministic, and it is fixed at compile time. If `rar_popiii_data.inc` declares `parameter` arrays — which the `parameter::norm` expression and direct table indexing both suggest — there is no initialisation order, no OpenMP race, and every rank sees identical values. Confirm that; a runtime-filled table would invalidate it.

**Module ABI is not at risk in this build.** `rar_popiii_constants.inc` lands in the same module specification part as the pre-existing `rar_popiii_data.inc`, so it inherits the same default accessibility, and `test_rar_popiii.f90` already duplicated the data include without collision — so the `only:` discipline in that program already holds. The include-path dependency (`-I` reaching `patch/lagRamses/` from a test compiled in `tests/load_balance/`) is likewise pre-established by the existing data include, and build 1767027 compiling and running the split test confirms both empirically. The residual is a maintenance hazard only: including the constants in any scope that `use`s the module without `only:` will break.

## Findings requiring action

**1. The dispatch criterion is a bare `0d0`, not a consumed constant. (Required.)** In the appended list, the element between `p3_event_energy` and `p3_gyr_to_myr` is a literal `0d0`. If the dispatch site tests metallicity against its own literal, changing that literal changes the model and leaves the identity untouched — the precise failure the prior review named ("the identity records values that are not the consumed ones"). This is the one place where the diff records a value rather than binding one. The comment "version 1 means exact-Z=0 dispatch" is documentation, not enforcement. Add `p3_dispatch_metallicity` to the constants include, make the dispatch site consume it, and bind that symbol.

**2. `rar_popiii_data.inc` is sourced from a build directory, not from `$revision`. (Required to resolve, cheap.)** The sbatch copies `$popdata` from `builds/g434_birth_1752438/source/` under hash pin `e8c8a899…`, while every other source file comes from `git show "$revision:…"`. Those tables are now bound into the checkpoint identity, so the identity's provenance points at a build tree rather than the recorded revision. Extract it from `$revision` like the rest and keep the hash check as proof the repo copy matches.

**3. The new gate asserts presence, not success.** `grep -Fq RAR_POPIII_SPLIT_MAX_REL` succeeds on a line reading `RAR_POPIII_SPLIT_MAX_REL 1.0e+00 FAIL`. The sibling check greps `'PASS: reset and append particle-tree descent'`. Under `set -e` plus the `ERR` trap a nonzero exit from the test is still caught, so this is a weakening rather than a hole — but tighten it to a `PASS` token for symmetry.

**4. The removed `cmp` leaves no behavioural-equivalence guard.** Replacing `cmp patch/lagRamses/rar_popiii.inc "$donor/…"` with a hash assertion on the *prior* file was necessary — the file legitimately changed — but it means the new file's content is pinned only by `revision.txt` plus git, and nothing checks that the refactor preserved outputs. The split test checks internal self-consistency, not equality with the prior build. Since the prior binary exists in `builds/g434_birth_1752438`, the strongest and cheapest evidence against a silent model change is to evaluate `p3_source` on a fixed grid of `(birth, t0, t1)` under both binaries and require bitwise equality. I argue equivalence statically above; this would settle it. It also covers the one residual my static argument cannot: a toolchain change that alters the folded `norm`, which by design does not change the identity.

**5. `channel_snii` and the `1:11` tracked-element split are version-tag-only, inconsistently with tag 12.** The radioactive tag binds `real(iradioactive,…)` and `real(iradioactive+1,…)`; Pop III binds no channel index, so a renumbered channel enumeration would book the energy elsewhere under an unchanged identity. Likewise `gas(1:11)`: widening the tables to 13 columns fails closed via `n_col`, but editing `1:11` to `1:10` does not. Append `real(channel_snii,stellar_dp)` and a named `p3_tracked_elements`; two elements, and it matches practice already in the same routine.

**6. Residual shape ambiguity.** `size(p3_grid,1)` is not recorded — `n_mass` is inferred from `size(p3_mass)`, which is only safe if the grid has exactly that many rows, and `p3_grid(i+1,:)` is indexed one past `i`. Record `size(p3_grid,1)` and `size(p3_life_myr)` explicitly; three extra doubles removes the reasoning the review wanted removed. Also state the flattening convention — `reshape` is column-major — in the version comment, since the recorded dims otherwise do not let a reader reconstruct the table.

**7. The tag-13 interaction is neither ordered nor forbidden.** The `#error` guard excludes SNRT, dust, radioactive and CUDA, but not the low-Z clamp. If both can be compiled in and the clamp runs before dispatch, Pop III never fires, and the identity records both tags' values without their ordering. Add an `#error` for the combination, or bind the order.

**8. Two version markers with no coupling.** The build greps `RAR_POPIII_V1` from the binary while the identity writes `1d0`. Nothing ties them; a bump can update one and miss the other. Derive the string from the same constant, or note the pairing at both sites. Also confirm tag `14` collides with no other conditional block.

**9. The sidecar note for the 44 MB checkpoint is not in this diff.** The review asked for it, because a non-Pop III binary will still accept that file and the file must not be modified. I see no such note here.

## Standing limitations to keep explicit

- Negative restarts A and B have not been run. The rejections above are argued from the reader's `status = 14` path, not demonstrated.
- The identity binds model *inputs*, not the toolchain. `norm` is folded at compile time and deliberately unbound, so compiler-version provenance (`compiler.txt`, `artifacts.sha256`, the reused donor link line) remains the only control over it. Finding 4 is the compensating check.
- Identity remains necessary, not sufficient, for restart equivalence: the star-formation RNG seed, per-star birth mass/time/metallicity round-trip, `dtold`/`dtnew`, and the unbound adaptive-birth parameters (`rar_birth_cut`, `rar_birth_level`, `mass_cut_refine`, `m_refine`) are all outside it. Consistent with the diff touching no restart guard, the default `nrestart/=0` rejection stays in force, which is correct.
