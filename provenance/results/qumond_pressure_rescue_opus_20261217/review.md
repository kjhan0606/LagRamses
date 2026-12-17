# Verdict: REVISE (small)

I found no demonstrated production corruption. With the switch off, the new branches reduce to the old logic by inspection. The collectives are uniform **if** every rank sees the same environment. Most numerical holes below fail closed later, at `qumond_composite_runtime.f90:141-144`, but they spoil the ledger or misattribute the failure.

**Scope:** a pass shows that the rescue gets the uniform run past its failure, and at what energy cost. The run deliberately writes no checkpoint, so it cannot itself become the RAR parent.

This is a reading of the supplied text only. Nothing was compiled or run.

## Ranked findings

### Fix before compiling

**1. The rescue predicate and committed energy are not airtight (fact, `godunov_fine.kjhan.f90:395-416`).**
- **Zero energy:** with `beta_fix=0`, `e_trunc=0`, so `e_cons==0` is neither rescued nor counted as bad.
- **NaN threshold:** if `div` is Inf or NaN, `0*Inf` makes `e_trunc` NaN. The comparison is then false, so a negative `e_cons` passes unrescued and unreported.
- **Roundoff:** `e_prim>0` does not guarantee that `(e_prim+e_kin)-e_kin>0`. In very cold, high-Mach cells, the committed internal energy can round to zero or negative.
- **Density:** `d=max(rho,smallr)` can hide an invalid density during the rescue.
- **Consequence:** the publish check at line 518 should abort in these cases, but the rescue log would be wrong or missing.

**2. The switch is read separately on each rank (fact for the `qh_*` switches; inferred for `qumond_pic_switch`, whose body is not shown).**
- If the launcher does not export the variable everywhere, some ranks enter `MPI_Allreduce` and others do not.
- A rank without the switch should first hit the `pressure_fix` rejection at line 377. That calls `clean_stop`, not `MPI_Abort`, so it may hang (hypothesis).

**3. Output protection is incomplete.**
- **Fact:** only `qumond_check_checkpoint` refuses to write, and you state that HDF5 checkpoints call it. Binary and manual output are unverified.
- **Fact:** the guard checks `aout(1)` and `tout(1)`, not the active `iout`.
- **Hypotheses:** a restored `iout>1`, a signal or walltime dump, a step-0 dump or a final dump could bypass the guard.

**4. The ledger is lost when it matters most (fact, lines 455-461).** An invalid cell aborts before the count and energy are printed, and the message merges three different causes.

**5. DUST_DYNAMICS with WITHOUTMPI has changed (fact).**
- The patch removes the unconditional `mpif.h`, while the dust block still uses MPI names. With `implicit none`, that combination now lacks their declarations.
- It may already have failed at link time, but the change is unnecessary.

### Verify in the source before running

**6. `pressure_fix` is newly reachable in the composite path.**
- **Fact:** line 377 previously prohibited it for `qh_evolve`.
- **Unknown:** whether the composite hydro driver allocates, updates and reverse-communicates `enew` and `divu` correctly.
- In standard RAMSES, the reverse exchange matters mainly for coarse-fine fluxes, so a uniform mesh may not need it. Confirm this in your fork.

**7. The guard may run after the first rescue.** `qumond_history_enter` is visible at line 517, after transport. The excerpts do not show an earlier call before the first `set_uold`.

**8. `fail` must call `MPI_Abort`.** The new positivity and feedback checks are rank-local. If `fail` only finalizes or stops, other ranks can deadlock. Existing checks share this dependency.

**9. Other builds must resolve the new symbols.** A cuRamses file now needs `qh_evolve`, `qumond_pic_switch` and `qumond_history_abort` from `poisson_commons`. Any target using a different `poisson_commons` will fail to compile. Also check the `mpi_mod` build dependency.

### Minor

- **Redundant ledger column:** with zero beta, every accepted rescue has `e_cons<0<e_prim`. `rescue_absolute` therefore duplicates `rescue_delta`.
- **Integer range:** the default-integer count is safe for 1024³ cells but could overflow at 2048³.
- **Precision:** `MPI_DOUBLE_PRECISION` is wrong if `dp` is single precision, unless `mpi_mod` remaps it.
- **Compiler flags:** finite-math options such as `-ffast-math` can defeat `ieee_is_finite`.
- **MPI_OLD:** mixed integer and real `MPI_Allreduce` buffers may need the compiler's argument-mismatch flag.

## Checks that look sound

| Item | Assessment |
|---|---|
| Ledger sign | Positive means thermal energy added |
| Ledger units | Energy density × `dx**ndim` gives code energy. In supercomoving units, convert with each step's `aexp` before summing as physical energy |
| OpenMP | Reductions and private variables are correct, and there is no MPI inside the parallel region |
| Early return | Uniform if `numbtot(1,:)` is the usual global count |
| Particle sums | Uniform, given a uniform switch and `pic` |
| Source mode | Enabled sources with zero stars are permitted. Keep the source switches identical to the checkpoint |
| Feedback test | Exact comparison is appropriate: `set_unew` copies the values, and a zero reverse contribution preserves equality |
| `NENER` | The endpoint formula is valid because this cosmological path requires `nener=0` |
| Non-QUMOND runs | Physics is unchanged, though the switch is silently ignored if QUMOND history is off |

## Minimal fixes

**A. Replace the rescue test and commit.** Declare `e_new,e_commit` as `real(dp)` and add both to the OpenMP `private` list. This replaces both the separate `rescue_bad` test and the existing `if(e_cons<e_trunc)` block:

```fortran
if(pressure_rescue)then
   if(.not.ieee_is_finite(e_cons).or..not.ieee_is_finite(uold(ind_cell,1)).or. &
        uold(ind_cell,1)<smallr.or.son(ind_cell)>0)then
      rescue_bad=rescue_bad+1
   else if(e_cons<=0d0)then
      e_new=e_prim+e_kin
      e_commit=e_new-0.5d0*sum(uold(ind_cell,2:ndim+1)**2)/uold(ind_cell,1)
      if(.not.ieee_is_finite(e_prim).or.e_prim<=0d0.or. &
           .not.ieee_is_finite(e_commit).or.e_commit<=0d0)then
         rescue_bad=rescue_bad+1
      else
         rescue_count=rescue_count+1
         rescue_delta=rescue_delta+(e_new-uold(ind_cell,ndim+2))*cell_volume
         rescue_min=min(rescue_min,e_commit)
         uold(ind_cell,ndim+2)=e_new
      endif
   endif
else if(e_cons<e_trunc)then
   uold(ind_cell,ndim+2)=e_prim+e_kin
endif
```

**B. Make the switch uniform.** Read it once in `qumond_history_configure`, compare its global MIN and MAX, and abort on disagreement. Store it as a module logical and use that everywhere. Reject the switch if `qh_evolve` is false.

**C. Run the guard early.** Put the rescue guard in a small routine called from both `qumond_history_enter` and the start of `qumond_evolution_begin`.

**D. Block output at the common entry point.** Refuse the rescue switch at the top of the shared dump routine, before any directory or file is created. Keep the HDF5 check as a backup.

**E. Make the ledger useful.** Print and flush before aborting. Include `rescue_bad` and `aexp`, and replace `rescue_absolute` with total thermal energy after the update.

**F. Restore the dust build's old behavior.** Keep `include 'mpif.h'` in the declarations for `DUST_DYNAMICS && WITHOUTMPI`.

## Finite decisive test

1. **Build:** compile the target, one non-QUMOND build that uses this file, and any supported dust or serial build.
2. **Switch off:** run the old and new binaries for a few steps with identical ranks, threads and flags. Require bitwise-identical gas state. Any difference is a NO-GO until explained.
3. **Fault checks:**
   - Use a temporary test hook to inject negative `e_cons` with valid `e_prim`, zero `e_cons`, and invalid `e_prim`. Expect rescue, rescue and abort, respectively.
   - Set the switch on only one rank and expect a prompt abort.
   - Request a dump and expect a refusal with no files created.
4. **Target run:** restart from the actual zero-star checkpoint and stop a fixed number of steps past the known failure.
   - Before the first rescue, the gas state should match a `pressure_fix=.false.` run with the same layout. This assumes `pressure_fix` only affects `enew` and `divu` until then, as in standard RAMSES.
   - Repeat once with a different rank and thread layout. Expect agreement within a preset tolerance, not bitwise identity.

**Decision rule:** set the step limit and the maximum allowed `rescue_delta / E_thermal` before running.

- **Pass:** the run clears the known failure with `rescue_bad=0`, no stars or feedback, positive endpoint energy, and rescue energy below the limit.
- **Stop this approach:** `e_prim` is invalid, the energy limit is exceeded, or rescues grow persistently. Investigate the hydro, timestep or gravity coupling instead of raising `beta_fix`.

**GO condition:** apply A-F, then confirm items 6-9 in the source.
