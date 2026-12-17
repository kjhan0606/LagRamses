# Audit: opt-in sub-grid stellar yield lookup (`a885ed3c`)

## Scope and limitations

Text-only review of the supplied diff and prior design review. I did not compile, run, or read any other file. Several load-bearing conclusions depend on code not shown — specifically `source_identity`/consensus construction and its restart comparison, the provider domain checks (code 3), how `population%birth_metallicity` is consumed downstream of `deposit_one_star`, the module's `use` statements, the error-code registry, and the callers' handling of a nonzero `ierr`. Where that is the case I say so rather than assert.

## Q-GOAL — alignment

Aligned, as enabling infrastructure rather than as a result. The flag touches only the source lookup: gas chemistry, cooling, the initial composition, and `zp` are untouched, and the stored star metallicity is demonstrably unchanged in the hunk (`zp(ipart)` is read; nothing assigns to it). It unblocks the `RAR_POPIII` configuration, which otherwise aborts with code 53 on the first birth in numerically diluted ejecta — a real prerequisite for the stellar-feedback/metal path in the LCDM-versus-QUMOND differential. Nothing here reaches into dust or RT. The labelling (`_V1` tags, opt-in env var, contract extension) keeps it legible as a diagnostic, consistent with the uncalibrated, no-floor policy.

## Q-LEAN — gates

Lean in the right places, with two exceptions.

Five new error codes (190–194) for one flag reads heavy at a glance, but they are startup validation on a fail-closed path, not process gates, and 190/194 catch genuine foot-guns. Acceptable. 192 conflates "restart" with "grid not ready", so a user who hits it cannot tell which — worth splitting or extending the message.

The two exceptions:

1. **Per-birth logging** (below) is instrumentation that grows with the simulation and still cannot answer the question it appears to serve.
2. **The build-script change removes a check rather than adding one**, which is the opposite of lean in the sense that matters here — it trades a hard gate for reviewer attention.

## The flagged deviation: clamping for all source uses including SNIa

This is not a deviation from candidate A — it is what A specifies. The prior review's instruction was explicit: apply the clamp once where `population%birth_metallicity` is set in `deposit_one_star`, so every downstream consumer sees the same value. Under A the population *is* enriched, SNIa *is* on, and a per-provider clamp would be the real deviation: it would produce a single particle whose core-collapse channel believes Z = Zmin while its SNIa channel believes Z ≈ 1e-12, splitting the delay-time distribution, the event count and the prior-return reconstruction (codes 73/74/83) across two different birth metallicities. One Z per particle keeps the ledger single. Endorsed as implemented.

Two riders:

- Because `lowz_table_min = minval(yield_table%hm_z)`, the clamped value is the exact grid node, so bracket code that compares nodes by equality lands on the node instead of interpolating from an edge — correct, and the reason the literal `1e-11` was rightly avoided.
- The floor is taken from the **high-mass** grid only, but is applied to **all** providers. If the AGB/low-mass table, the lifetime table, or the SNIa DTD has a *higher* minimum node, clamping to `hm_z`'s minimum still leaves them out of domain and the code-3 abort returns — exactly the outcome A exists to prevent. The prior review listed this as an assumption to be verified by its test 1; **that test is not in this diff**, so the assumption ships unverified. This is the main gap my validation proposal closes.

## Findings

### Source/ledger integrity — one open question, potentially material

Mass closure is unaffected: the return is debited from the particle. Element closure depends on something not visible here. If each provider returns absolute element masses read from the table, the clamp's cost is bounded at ~Zmin × returned mass (~1e-11 relative) and is a table-lookup error, not a leak. But if any provider builds the *unprocessed* ejecta composition by scaling the returned mass by `birth_metallicity`, the clamp injects metals that were never in the particle — a sign-definite creation of order (Zmin − zp) × returned mass, which is tiny but is not roundoff, and which would legitimately trip the stop condition "an element budget mismatch exceeds roundoff". **Severity: medium, pending inspection of the ejecta-composition path.** Cannot be resolved from the excerpt.

### Stored star metallicity — unchanged, confirmed in-hunk

`zp` is read only; the clamp mutates the transient `population` object. Clamped stars remain identifiable afterwards by `zp < Zmin`, so no new per-particle state was needed and none was added. Correct.

### Zero and table-minimum cases — correct

| Birth `zp` | Clamp fires | Path |
|---|---|---|
| exactly 0 | no (`>0d0` false) | PopIII branch, existing `nrestart`/MPI guards intact |
| negative (advection undershoot) | no | PopIII branch — pre-existing behaviour, deliberately not rescued |
| 0 < zp < Zmin (e.g. 2⁻⁴⁰) | yes | clamped to the exact node |
| zp == Zmin | no (`<` is strict) | passes through bitwise |
| zp one ULP above Zmin | no | normal interpolation |

The strict `<` plus `minval` is the right pair: there is no path by which a star at exactly Zmin gets a value differing from the node it already sits on.

### Invalid configurations — correct, with one soft edge

The `get_environment_variable` status handling is right: `status < 0` catches truncation, so a 17+ character value is rejected as 190 rather than silently truncated to `1`. Unset (status 1) and unsupported (status 2) both fall through to disabled, which is the safe direction. Precedence in `lowz_table_floor_enabled = lowz_status==0 .and. trim(lowz_env)=='1'` parses as intended. `' 1'` is rejected (leading blanks survive `trim`), `'1 '` is accepted — both correct. Soft edge: an empty value (`RAR_STELLAR_LOWZ_TABLE_FLOOR=`) is treated as off rather than invalid. Defensible, since off is fail-closed, but it is an asymmetry with `'2'` being fatal.

On every error path 191–194 the flag is left `.true.` while `lowz_table_min` keeps a bad value. This happens to be safe — with `lowz_table_min` at 0, negative, or NaN, the condition `>0d0 .and. < lowz_table_min` can never be true, so no silent clamp occurs even if `deposit_one_star` were reached. Safe by accident, not by construction. Set the flag `.false.` on each error path. **Severity: low.**

The `#ifndef RAR_POPIII` block inside the runtime `if` is legal; when the macro is defined the body vanishes, and when it is not, the trailing statements are unreachable (some compilers will warn). No semantic problem.

**Unverifiable:** `ieee_is_finite` requires `ieee_arithmetic` in scope; the `use` statements sit above the hunk. Confirm before trusting that this builds. Likewise confirm 190–194 do not collide with existing codes.

### MPI consistency — relies entirely on inherited machinery, with a possible collective hazard

The env var is read independently on every rank; `myid==1` gates only printing. The diff adds **no cross-rank consensus check of its own**. Agreement is delegated to the pre-existing source consensus via the `values` extension — a rank with the flag off produces a shorter identity array, so a heterogeneous environment should surface as an identity mismatch. `lowz_table_min` derives from the table, which is itself identity-bound, so the value agrees wherever the table does. That design is sound *if* the consensus compares content and length and aborts; I cannot confirm either from the excerpt.

The concrete hazard: codes 190–194 `return` before `sources_initialized=.true.` and before whatever collective the consensus performs. If a launcher propagates the variable to some ranks only (`mpirun -x` style), the erroring rank exits the routine while the others proceed into a collective — deadlock or mismatched collective rather than a clean abort. Whether this bites depends on whether callers reduce `ierr` across ranks before acting. **Verify this; it is the one place the guards could hang a job instead of failing it.**

### Checkpoint identity and startup guard — the refusal is airtight in both directions, conditionally

Flag on + `nrestart/=0` is refused by 192. The non-obvious case is the inverse: a checkpoint written with the flag on, then restarted with it off. Then 192 is skipped, but the reconstructed identity lacks tag 13 and must mismatch the stored contract. The identity extension is what closes that hole, and it is the right call to have added it even though flag-on restarts are refused. This rests entirely on the stored contract being compared on restart with a fatal mismatch — **the single most load-bearing unverified assumption in the change.**

When the flag is off, `values` is byte-identical to before, so existing exact-Z, SNIa-off checkpoints stay readable as the comment claims.

One format concern: `13d0,1d0,lowz_table_min` is appended **before** the pre-existing `2d0`/`10d0`/`11d0` extensions, breaking the apparent append-in-tag-order convention. Construction is deterministic, so a hash over the array is stable and nothing breaks today. But any consumer that walks the tag stream sequentially will meet 13 ahead of 2 — a latent trap for whoever adds tag 14. **Severity: low; worth reordering now while nothing depends on it.**

### Fortran semantics and logging

`write(*,*) 'RAR_LOWZ_TABLE_FLOOR_APPLIED_V1', zp(ipart), lowz_table_min` is inside `deposit_one_star`, unthrottled: one line per clamped birth, on rank 1 only. In a run forming stars in the diluted fringe this is the common case, not the exception, so it inflates the log and perturbs I/O timing — and because non-root ranks are silent it still cannot be summed into the three-class birth-mass census the prior review actually asked for. Replace with per-rank counters and mass accumulators, reduced and printed once per coarse step (or at end), optionally keeping a "first N occurrences" trace. **Severity: medium for a production-length run, low for a four-step fixture.**

Minor: both new prints are list-directed, so the logged value of `lowz_table_min` has compiler-dependent precision. Use an explicit `ES24.17` if the validation is going to assert that the enabled value equals a fixture's Z exactly.

### Build-script change — highest-severity finding

Replacing

```
cmp patch/lagRamses/stellar_ramses_runtime.f90 "$objects/../patch/..."
```

with a recorded `donor_runtime.sha256` converts a hard equality gate into a note for a reviewer. The job links against prebuilt donor objects and `.mod` files, and this commit *changes the module's saved-variable set*. If any donor object was compiled against the previous `.mod`, the resulting binary is inconsistent — the classic stale-module hazard, and precisely what `cmp` made moot. Adding `donor_runtime.sha256` to `inputs.sha256` is partial mitigation: the donor hash is now recorded and bound into build identity, so a divergence is *visible* in a manifest diff. But recording is not gating; nothing aborts.

Remediation is one line and uses an idiom already present two lines below, so there is no cost argument for the weaker form:

```sh
printf '%s  %s\n' <expected-sha256> "$objects/../patch/lagRamses/stellar_ramses_runtime.f90" \
  | sha256sum --strict --status -c
```

That keeps the deliberate recompile-from-revision behaviour while restoring a fail-closed check on the donor side. Also confirm whether the donor's `stellar_ramses_runtime` objects are discarded and all dependents recompiled; if they are, say so in the comment, because that is the fact a reviewer needs and the comment does not currently supply it.

## Proposed validation — one job, three legs, one fixture

Targets the two genuine gaps (provider domain coverage at Zmin; the element-leak question) plus the load-bearing restart assumption. Four steps each; no new harness.

**Leg 1 — Zmin fixture, flag off.** Uniform initial Z = `minval(hm_z)`. Must complete with zero source errors and produce nonzero AGB *and* SNIa transactions. This is the cheapest test that every provider accepts the exact node, and it runs on the default build.

**Leg 2 — 2⁻⁴⁰ fixture, flag on.** Assert: `RAR_LOWZ_TABLE_FLOOR_ENABLED_V1` prints a value bitwise equal to leg 1's Z; zero PopIII transactions; every `zp` bitwise 9.094947017729282e-13 at end; gas + star mass closes to roundoff; each element's gas gain equals its summed transactions; and per-particle return per unit `mp0` at equal age matches leg 1 to 1e-12 relative.

The leg-1/leg-2 pair is what localizes the ledger question. If a provider scales unprocessed ejecta by `birth_metallicity`, the *return* comparison still matches leg 1 while the *element budget* gains ~Zmin × returned mass that no particle debited — the two assertions together distinguish "table-lookup error" from "metals created".

**Leg 3 — inverse restart.** Checkpoint leg 2 at step 2, restart with the variable unset. Must abort on contract mismatch, not restart successfully. This is the only cheap test of the assumption the whole refusal design rests on.

Add a startup-only matrix over the values `unset`, ``, `0`, `1`, `2`, `01`, `' 1'`, and a 20-character string, asserting exit 190 for exactly the last four. Seconds of runtime, and it pins the parsing semantics against future edits.

## Verdict

The clamp itself is correct, minimal, and faithful to the reviewed design, including the SNIa handling that the prompt framed as a deviation. Ship the runtime change. Before it is used for anything: restore the donor-source gate in the sbatch (one line, existing idiom); replace the per-birth print with reduced counters; reset the flag on error paths; and confirm the three unverifiable dependencies — `ieee_arithmetic` in scope, the consensus/restart contract comparison being fatal, and whether any provider scales ejecta composition by `birth_metallicity`. The last of those is the only one that could make this more than a bookkeeping-neutral diagnostic.
