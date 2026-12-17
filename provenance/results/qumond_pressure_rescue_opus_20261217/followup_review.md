# Verdict
- **Q-GOAL: ACCEPT, conditionally.** The design can show whether the rescue gets the uniform run past its failure, and at what energy cost.
- **Q-LEAN: ACCEPT.** I would not remove anything, and only two small edits are needed.

**GO now** for compiling and the switch-off comparison. **Hold the rescue run** until edits 1-2 are in and source checks A-D pass. I found no demonstrated silent corruption in the fully configured mode. This is a reading of the excerpts only; nothing was compiled or run.

## Required edits

**1. The safety guard can be skipped (`poisson_commons.f90:247`, `:344`).**
- Configure requires `qh_evolve` for the rescue, but not `qh_enabled`.
- `qumond_history_enter` returns at line 344 if `qh_enabled` is false, before the beta, mesh, sink and output checks.
- With `PRESSURE_RESCUE=1`, `EVOLVE=1` and `STAGE_HISTORY` unset, the rescue flag stays on without those checks.
- Lines 296-326 were not supplied and may already reject this. The fix is cheap either way:

```fortran
if(qh_pressure_rescue.and..not.(qh_enabled.and.qh_evolve.and.qh_publish))then
```

**2. The failure ledger can still be lost (`godunov_fine.kjhan.f90:472-480`).** Other ranks can reach `MPI_Abort` while rank 1 is still printing. Add a barrier inside the failure branch, before the abort:

```fortran
#ifndef WITHOUTMPI
        call MPI_Barrier(MPI_COMM_WORLD,rescue_status)
#endif
```

This ensures rank 1 has flushed first, although the launcher could still drop buffered output.

## Previous findings

| # | Finding | Status |
|---|---|---|
| 1 | Rescue predicate | **Fixed**, subject to compiler flags (check D). Zero, NaN, invalid density and roundoff are handled |
| 2 | Per-rank switch | **Fixed** for the rescue switch. The other `qh_*` switches are still read per rank |
| 3 | Output protection | **Fixed** for `dump_all` |
| 4 | Lost ledger | **Partly fixed**; needs edit 2. Causes are still merged, which is acceptable |
| 5 | Dust without MPI | **Fixed**: the old include is restored there, and `mpi_mod` covers MPI builds |
| 6 | `enew`/`divu` handling | **Open**: the composite transport driver is not shown |
| 7 | Late guard | **Fixed** given your stated call order and `poisson=.true.`, apart from edit 1 |
| 8 | Abort behaviour | **Fixed** for `qumond_history_abort`; **open** for `fail`, whose body is not shown |
| 9 | Other build targets | **Open**: each needs a `poisson_commons` with the new symbols |

## Requested checks

**Default-off: sound by inspection.**
- The old truncation arithmetic is unchanged, and `pressure_fix` is still rejected without the rescue.
- Every run reaching configure with more than one rank now performs two extra reductions.
- An empty or malformed rescue variable aborts even a non-QUMOND run. That is fail-closed, but leave the variable unset or use `0`.
- Compiler code generation may still change, so the bitwise comparison is needed.

**MPI ordering: sound, with two conditions.**
- The MIN and MAX reductions run before any decision on the switch. Absent maps to 0 and invalid to -1, so mismatches abort on all ranks.
- The five ledger reductions have the same order on every rank and sit outside the OpenMP region.
- **Condition 1:** `numbtot(1,:)` must be global. If it were local, a rank with no grids would return at line 335 and the others would hang.
- **Condition 2:** the first call to configure must be collective, because it now contains reductions. A rank-local call before `amr_step` would hang.

**No-output entry point: sound.**
- The guard at `output_amr.kjhan.f90:25` precedes `write_screen`, the counter changes and all file creation. The two earlier returns write nothing.
- Configure at `amr_step:157` precedes the dump at `:356`, so the flag is already set.
- The guard covers `dump_all` only. If `dump_all` returns early, `clump_finder` at `:359` can still run, so set `clumpfind=.false.`. Also disable any movie or light-cone output.

**Two scalar reads: safe, but incomplete.** I take this to mean `aout(1)` and `tout(1)`.
- The guard checks element 1, while the trigger at `amr_step:350` uses `iout`.
- A restored `iout>1` could trigger a dump, but `dump_all` would abort before writing. The risk is a wasted run, not a stray file.
- Adding `iout/=1` to the guard's rejection list would catch it early.
- If you meant the MIN/MAX pair, that is correct as written.

**Restart identity: adequate for this diagnostic.**
- The step, proper time and source mode are checked against the checkpoint, and the generation is restored from it.
- The rescue switch and `pressure_fix` are not part of that identity. This is acceptable only because the run cannot write a checkpoint.
- Record the parent checkpoint, binary, namelist and environment with the log.

## Source checks before the rescue run

- **A. `enew` and `divu` (most important):** confirm composite transport initializes both each step, updates them with the fluxes, and calls `set_uold` once per level. Stale but positive `enew` would pass every guard and give a **false pass**.
- **B. `fail`:** confirm it calls `MPI_Abort`. The checks at `qumond_composite_runtime.f90:539` and `:687` are rank-local and could otherwise hang.
- **C. Collective assumptions:** confirm `numbtot(1,:)` comes from a global reduction, including after HDF5 restart, and that no rank-local path calls configure first.
- **D. Compiler flags:** use strict floating-point settings, such as `-fp-model precise` for Intel, and no `-ffast-math`. Otherwise `(e_prim+e_kin)-e_kin` may be simplified to `e_prim`, defeating the roundoff check.

Also confirm that `npart` is updated when stars form, since the birth tripwire depends on it.

## Smallest decisive experiment

1. **Switch off:** compare old and new binaries for a few steps with the same layout. Require bitwise-identical gas.
2. **Fault checks:** set the switch on one rank only, omit `STAGE_HISTORY`, and request a dump. Each should abort promptly, and the dump should create no files.
3. **Rescue run:** restart from the zero-star checkpoint and stop a fixed number of steps past the known failure.
4. **Repeat:** run once with another rank layout and compare within a preset tolerance.

Set the limit on `rescue_delta/rescue_thermal` beforehand. The ratio is valid within each row because both values share the same units and epoch. Do not add raw energies across epochs.

- **Pass:** the run clears the failure with `rescue_bad=0`, no tripwires, and energy ratios below the limit.
- **Reject the approach:** `e_prim` is invalid, the limit is exceeded, or rescues grow persistently.
- **Inconclusive:** it aborts at the endpoint positivity check (`:539`). The rescue acts before the final gravity kick and leaves tiny positive energies alone, so roundoff in the kick could still make a cold cell nonpositive. Investigate that separately rather than raising `beta_fix`.

A pass supports the rescue as a diagnostic only. It does not validate it for production or make the run a usable RAR parent.
