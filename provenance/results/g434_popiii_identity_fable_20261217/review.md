# Review: bind Pop III source to HDF5 restart identity

**Verdict: approve the identity append with three conditions; keep restart fail-closed in production.** This is based only on the text you pasted; nothing was run or read.

## Q-GOAL
- **Aligned, modestly.** The LCDM/QUMOND comparison needs feedback that cannot silently change across a restart, and Pop III governs the first enrichment in any zero-metallicity start.
- **The identity fix is worth landing on its own.** The Pop III restart rejection is compiled only into `RAR_POPIII` builds. As described, a non-Pop III binary can today resume a Pop III-written fixed-refmap checkpoint with a matching identity.
- **Restart enablement is a separate, lower-priority step.** It matters only once Pop III runs outlast one job allocation.

## Q-LEAN
- **Code:** one tagged append inside `phase0_source_identity`, plus shared `parameter` constants. No new attribute, dataset, hash or module is needed.
- **Tests:** two abort-at-init negatives and one restart equivalence run. Nothing more.

## Findings

**1. Dataset-length check (blocking, must verify).**
- The reader allocates `saved(size(values))` and reads that many elements from offset 0.
- If `hdf5_read_dataset_1d_dp_checked` does not require the stored extent to equal `size(values)`, a non-Pop III binary reads the matching prefix of a new Pop III checkpoint and passes.
- In that case the append protects nothing in that direction, and the same hole exists for whichever conditional tag is currently last.
- If the check is absent, add an explicit extent equality check. That is the one essential addition.

**2. Gating (must verify).**
- Identity is written and compared only when `user_source_model_requested()` is true.
- If the Pop III branch can be active with that false, abort at initialisation; otherwise the append is never exercised.

**3. Coverage of model-affecting constants.** The candidate list is incomplete:
- **Dispatch criterion.** The condition that routes a star to `p3_source` (exact Z=0 or a threshold) is not in the listed values and is the most important omission.
- **Interaction with tag 13.** If the low-Z clamp runs before dispatch, Pop III never fires. Bind the order, or forbid both being active.
- **Literals still in the code.** `10d0` and `100d0` appear in `p3_turnoff` and in the `p3_integral(lo,100d0,…)` call. The exponents `0.35`, `1.35`, `2.35` and the energy `1.2d51` are written out separately. The code must consume the shared constants and derive the exponents from one slope, or the identity records values that are not the consumed ones.
- **Only primitive values.** Do not bind `norm` or other derived quantities; constant folding can differ by compiler.
- **Dimensions.** Add `n_mass`, `n_life` and `n_col` before the flattened tables, since 120×12 flattened is otherwise shape-ambiguous.
- **Algorithm.** The version tag must stand for everything values cannot express, and be bumped when any of it changes:
  - log-log lifetime interpolation;
  - number-weighted linear yield interpolation;
  - terminal-only release into `channel_snii`;
  - columns 1–11 tracked and 12 untracked;
  - the Gyr-to-Myr factor;
  - the `1d-7` and `1d-12` thresholds.
- **Suggested layout:** `[14, version, dims, imf_lo, imf_hi, slope, E_event, Z_dispatch, tables]`, appended last under `#ifdef RAR_POPIII`.

**4. Identity change and old checkpoints.**
- **No capability is lost.** Pop III already rejects restart, so no existing checkpoint was resumable by a Pop III build.
- **The 44 MB checkpoint.** A new Pop III build rejects it by length mismatch; confirm a short read returns nonzero status and not garbage. A non-Pop III build will still accept it, and this cannot be fixed without modifying the file. Record that in a sidecar note next to it and leave the file untouched.

**5. Placement versus thread and rank initialisation.**
- **If the `p3_*` tables are module `parameter` arrays:** there is no initialisation order, no thread race, and every rank sees the same values. The identity must reference those same named objects, not copies.
- **If they are filled at runtime:** fill them in `phase0_prepare_sources`, outside any OpenMP region, before the identity call.
- **Position in the function:** append after the `high_mass_ready` check. Position does not otherwise matter, because the comparison is exact.

**6. Identity is necessary, not sufficient, for restart.**
- `p3_source` is stateless in `(birth, t0, t1)`, which is good.
- Equivalence still needs per-star birth mass, time and metallicity, the star-formation RNG seed, and `dtold`/`dtnew` to round-trip exactly. The RNG seed is the usual culprit.
- The trial lifts two guards at once, so a failure will need bisecting. That is acceptable for one fixture.
- The adaptive-birth parameters (`rar_birth_cut`, `rar_birth_level`, `mass_cut_refine`, `m_refine`) are bound by no identity. The same-namelist trial cannot detect this, and it blocks any production relaxation of `nrestart/=0`.

**7. Minimal tests.**
- **Negative A:** a non-Pop III binary reading the new fixture checkpoint aborts at initialisation. This tests finding 1.
- **Negative B:** the new Pop III binary reading the old checkpoint aborts. Use a read-only copy.
- **Equivalence:** one continuous run writes the mid checkpoint and the final snapshot; one resumed run writes the final only.
  - That is three snapshots, within the 512 MiB cap.
  - Fix the thread count and require bitwise equality of star IDs and state, gas, sink and budget.
  - It is vacuous unless Z=0 stars exist before the checkpoint and Pop III energy is nonzero in the resumed segment. The checkpoint must fall after first star birth, and the run must extend past about 3 Myr of stellar age. Assert both.
- **Skip:** multi-rank, QUMOND, extra checkpoints and identity unit tests.

**8. Fail-closed versus exact-content identity.**
- These are not alternatives. Fail-closed alone leaves the cross-binary hole in finding 1.
- Land the identity and length check unconditionally.
- Keep both restart rejections as the default, lifted only by an explicit experimental opt-in for this fixture.
- Production relaxation waits on the equivalence pass and on binding the birth parameters.
