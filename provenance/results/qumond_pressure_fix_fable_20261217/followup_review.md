You are right on both points: my guard and Gate B were mutually exclusive, and my early-return claim was wrong for the parent's mode. I ran nothing; **[OBS]** means read directly from the excerpts, **[INF]** means inferred and still to be audited.

## Q-GOAL

The goal is a QUMOND-vs-LCDM comparison with stellar, AGN and metal-cooling hydro, so the source-enabled path is the mainline and the first implementation must run in the parent's own source mode. A gas-only run is only a side test of the hydro kernel.

**Why the parent cannot be restarted with sources off [OBS]**

- `restore_hdf5.f90:227` aborts unless source-mode bit 0 (`qh_stellar_sources`, `poisson_commons.f90:141`) equals `pic`.
- `restore_hdf5.f90:231` aborts if `star.neqv.pic`, and `:232` requires the stored generation to equal `nstep_coarse` when `pic` is set.
- `qumond_composite_runtime.f90:414` fails on any difference in the mode integer.
- `poisson_commons.f90:168` requires `star`, `qh_stellar_pic` and `qh_stellar_sources` to be all equal, and `:167` forbids `ncpu>1` with PIC unless `qh_stellar_pic`.

**What that implies**

- **[OBS]** `qumond_stellar_endpoint` runs at every coarse step in this mode (`amr_step.jaehyun.f90:1275`), and `star_formation` is called unconditionally at `runtime:728-731`. Nothing in the excerpts ties births to the current star count.
- **[OBS]** `poisson_commons.f90:183-184` requires `m_star`, `n_star` and `eps_star` finite and positive, so births cannot be zeroed through those parameters.
- **[INF]** Raising `n_star` to suppress births would also shift the polytropic floor in `cooling_fine`, as in stock RAMSES. That would change the thermal state the diagnostic is meant to probe, without the checkpoint recording it.
- **[INF]** A code-level birth veto would be a new source transaction that needs its own mode bit, and it would be discarded once stars are required.

**Recommendation:** do not prevent births. Keep the parent's source identity and physics untouched, and bound the diagnostic with a fail-closed tripwire: the run stops at the first endpoint where the stellar roster is non-empty or feedback touches gas. If it trips before a=0.04752, the parent decision is "undecided, the star-coupled stage is needed", not a failure to suppress.

**Reassessment of the early-return claim**

I can see three publish call sites: begin (`runtime:426`), end (reported earlier, not in these excerpts) and the stellar endpoint (`:738`). Others, such as `qumond_regrid_endpoint`, are unseen.

- **Source-enabled mode: my claim was wrong.**
  - **[OBS]** At `:738`, `source_generation` was just incremented (`:737`), so `same_time_refresh` is true (`:120-121`), the early return at `:126` is skipped, and `:139-143` run.
  - **[OBS]** That check is on the state after the second kick, feedback, endpoint cooling (`:719-725`) and births, so it does check internal-energy positivity at the end of every coarse step.
  - **[INF]** The next begin then returns early, checking only density (`:127`), but the state was already validated. This assumes publish sets `published_generation` and that nothing unseen modifies gas between `:741` and the next begin.
- **Gas-only mode: the claim stands [INF].** There is no endpoint republish, so nothing checks positivity after the second kick before `set_unew` seeds `enew`. This depends on `saved_time` and `saved_gas` being set by the end publish.
- **First begin after restart [INF]:** probably the full check, if `saved_gas` is unallocated at that point.

Two further corrections to my earlier ordering:

- **[OBS]** `uold=unew` at `:676` deliberately bypasses `set_uold` (comment at `:675`), so the line-388 replacement never runs at the endpoint and the fix stays confined to the hydro step.
- **[OBS]** Cooling runs at the endpoint in this mode. Whether `amr_step:1121-1135` also cools is unseen; the "cooling holdback" comment at `restore_hdf5.f90:216` suggests it may not.

## Q-LEAN

**Corrected guard**

Replace "no star / `qh_stellar_sources` / `qh_stellar_pic`" with a whitelist; everything else calls `clean_stop`.

- **Mode 0, gas-only:** `.not.(pic.or.star.or.sink)`.
- **Parent mode:** `star`, `qh_stellar_pic` and `qh_stellar_sources` set, with no sinks. I expect integer 1, but read the checkpoint header to confirm; if it carries the regrid or zoom bits, this plan needs revisiting.
- **Unchanged:** `beta_fix=0`, `cosmo`, no populated level above `levelmin`, and not a DUST_DYNAMICS relative-motion build.
- **Checkpoint record:** do not put the flag in `qumond_source_mode`, because that would break `:414` against the parent checkpoint. Use schema 3, which is schema 2 plus fix-flag and `beta_fix` attributes.
  - `restore_hdf5.f90:212` must become `>=2` and `:225` must accept 3.
  - Schemas 1 and 2 read as fix-off.
  - Off-to-on needs an explicit logged opt-in; on-to-off is refused.

**Order of work**

1. **Audit, no compute.**
   - Every use of `enew`, `divu` and `pressure_fix` in `thermal_feedback`, `star_formation`, `cooling_fine` and `godfine1`.
   - Every `set_unew` call site (`:656` is one).
   - Where `published_generation`, `saved_time` and `saved_gas` are assigned.
   - Every publish call site.
   - Main-step cooling under `qh_stellar_sources`.
   - The global star-count variable.
   - The HDF5 writer.
2. **Read-only instrumentation on the flag-off build.**
   - Print the minimum internal energy after the second kick.
   - Print the global star count at begin and after `:734`.
   - Print whether `unew` equals `uold` on `mesh%cell` just before `:676`.
3. **Gate B0.** Restart the parent checkpoint with the flag off for a short run. The `RAR_QUMOND_EVOLVE_END_V1` and `RAR_NATIVE_STELLAR_ENDPOINT_V1` lines must match 1767929. This shows the build is neutral in the real mode and records the endpoint baseline.
4. **Add the flag, guard, schema 3, ledger and fail-closed checks.**
   - `e_prim` finite and positive for every replaced leaf.
   - `enew>0` in `set_unew`, on composite leaves only.
   - Positive internal energy after the second kick. It is the sole authority in gas-only mode; in parent mode it only localises a failure that `:738` would catch anyway.
   - Tripwire A: fail if `unew/=uold` on any leaf before `:676`. It is a direct observation that feedback deposited nothing, independent of star counts.
   - Tripwire B: fail if the global star count is positive after `:734` or at the restart begin.
5. **Gate A.** The 64³ gas-only box from before: flag off bit-identical, flag on at MPI 1 and MPI 16. It tests only the kernel and ledger.
6. **Gate B1.** Restart the parent with the flag on and the tripwires armed, through and past a=0.04752. Compare against 1767929 until the first replacement, then read the ledger. A tripwire stop is a recorded outcome.
7. **Later stages, each with its own gate.**
   - Lift tripwire B after a run where births do occur, checking the ledger against SF-eligible cells and restart identity.
   - Then sinks and AGN.
   - Then populated refined levels.
   - Then a joint `beta_fix` calibration across both arms.
