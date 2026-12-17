# Review: opt-in `pressure_fix` during QUMOND composite evolution

**Decision: GO FOR BOUNDED IMPLEMENTATION**, restricted to uniform, gas-only, cosmological runs with `beta_fix=0` (rescue-only), for target selection only. Anything with `beta_fix>0`, populated refined levels, stars/sinks or RAR-grade output is REVISE until the items in section 6 are established. I executed nothing; every statement rests on your excerpts and reported evidence.

## 1. Q-GOAL

- **[FACT]** The failed parent is target selection only. The path excludes BIMOND and FDM (`poisson_commons.f90:322,345,384`) and RT, tracers and `neq_chem` (`:381-385`). The extension should leave those exclusions alone.
- **[FACT]** Line 343 requires `omega_b≈omega_m`, so the QUMOND arm runs on a baryon+Lambda background.
- **[HYP]** If the LCDM arm uses a different `omega_m`, `hexp(a)` differs between arms. Any `beta_fix>0` then applies a different threshold per arm through `3.0*hexp*dx` (`godunov_fine.kjhan.f90:386`).
- **[HYP]** Cold high-Mach flow is generic at high redshift, so the QUMOND zoom will likely hit the same failure. That puts the extension on the critical path rather than making it a parent-only patch.
- **Judgment:** the step serves the goal as an unblocker. It does not validate the thermal state of the parent, and 1767929 stays a provisional selection snapshot.

## 2. What the excerpts establish

**Call ordering per step [FACT unless marked]**

1. `qumond_evolution_begin` restricts, publishes, refreshes ghosts and sets a common `dt` (`qumond_composite_runtime.f90:425-453`).
2. `set_unew` sets `enew = E - KE` from `uold` and zeroes `divu` (`godunov_fine.kjhan.f90:254-271`). Its call site is unseen.
3. `godunov_fine` runs (`amr_step.jaehyun.f90:1018`), then the reverse exchange, which includes `enew` and `divu` under `pressure_fix` (`:1047-1050`).
4. `set_uold` (`:1060`) applies the first gravity half-kick to `unew`, preserving `E-KE` by construction (`godunov_fine:474,490`). It then adds pdV to `enew` (`:651-652`), copies to `uold`, and replaces `E` with `e_prim+e_kin` where `e_cons<e_trunc` (`:382-389`).
5. The legacy sync kick is skipped under QUMOND (`amr_step:1067`), so the diagnostic label "godunov+sync" (`:1068`) is really post-transport plus first kick.
6. `cooling_fine` runs after the fix (`amr_step:1121-1135`).
7. `qumond_evolution_end` (`amr_step:1273`) restricts, publishes with the raw check (`runtime:140-143`), applies the second half-kick (`:518`), and checks only finiteness (`:530`).

**Consequences**

- **[FACT]** `enew` and `divu` are rebuilt every step, so no auxiliary field needs an HDF5 checkpoint. This is also why initial snapshots need not supply one.
- **[FACT]** Only `uold(:,ndim+2)` is modified at line 388, so mass and momentum must come out bit-unchanged.
- **[FACT]** With `beta_fix=0`, `e_trunc=0` and the replacement fires only where `e_cons<0`. That is the smallest departure from the current method.
- **[FACT]** Line 388 does not test `e_prim>0`.
- **[FACT]** After the second kick there is no positivity check, and the next `begin` publish returns early at `runtime:126-137` before reaching `:140-143`. A nonpositive energy after the kick, or after the stellar endpoint, would therefore seed `enew` unchecked.
- **[FACT]** The guard requires `nlevelmax>levelmin` (`poisson_commons:323`), so a "uniform" run has an empty upper level.
- **[HYP]** On a uniform mesh the reverse exchange of `enew`/`divu` is trivially zero, so a uniform gate does not exercise coarse-fine or MPI reflux of `enew`.

## 3. Could it bias QUMOND vs LCDM?

Yes, through three routes:

1. **Trigger rate.** The rate depends on the thermal-to-kinetic ratio and the local divergence, which differ between baryon-only QUMOND infall and DM-driven LCDM infall. The injected energy `Σ(e_prim-e_cons)V` will not match between arms.
2. **Suppressed shock heating at `beta_fix>0` [HYP].** My estimate is that with beta of order 1, `e_trunc ~ beta*rho*(Δu)²` is comparable to strong-shock post-shock thermal energy. That would alter accretion heating, cooling and star formation, and so g_bar.
3. **Hubble term.** The `hexp` asymmetry noted in section 1 applies for any `beta_fix>0`.

Your LCDM results (U/U0 of 2.18, 1.35 and 1.08 at `beta=0` against about 1.00006 at `beta=1`) show the conservative path spuriously heats cold gas, with the excess shrinking at higher resolution. Rescue-only does not cure that; it only removes the abort. Choosing beta is a separate science calibration. It must be identical in both arms and is not decided here.

## 4. Implementation bounds

- **Guard.** Keep line 360 rejecting `pressure_fix` unless a new default-off flag is set (for example `qh_pressure_fix`), and reject the flag without `pressure_fix`. For the first version also require all of:
  - `cosmo`, with a finite `beta_fix` equal to 0;
  - no `star`, `sink`, `qh_stellar_sources`, `qh_stellar_pic` or `qh_regrid`;
  - no populated level above `levelmin`, checked at runtime via `numbtot`;
  - not a DUST_DYNAMICS relative-motion build.
- **Positivity invariants.** Keep `runtime:140-143` unchanged as the final authority, and add three fail-closed checks:
  - `e_prim` finite and positive for every replaced leaf;
  - `enew>0` at initialisation in `set_unew`;
  - positive internal energy after the second kick, next to `:530`.
  
  No silent floors.
- **Ledger.** Per step, summed over owned leaves only (`son==0`) with an MPI reduction: replaced count, `Σ(e_prim-e_cons)V`, minimum `e_prim`, and maximum overdensity of replaced cells.
- **Checkpoint.** Record the flag and `beta_fix` in the checkpoint. Allow an off-to-on restart only with an explicit, logged opt-in, in the same spirit as `runtime:414`.

## 5. Q-LEAN: the smallest sequence that changes the decision

1. **Source audit, no compute.** Read the unseen routines listed in section 7.
2. **Gate A: small uniform QUMOND box.** Use 64³, gas-only, adiabatic, sources off, no snapshots, 60 steps to mirror the LCDM tests. Three runs:
   - flag off, which must be bit-identical to the current build;
   - flag on with `beta_fix=0`, at MPI 1;
   - the same at MPI 16.
   
   Judge from the U/U0 ratio, the ledger, mass and momentum identity, and the positivity checks. If the replacement never fires, the gate is uninformative about line 388; say so rather than count it as a pass.
3. **Gate B: the decision run.** Restart 1767322's checkpoint at a≈0.02003 with the flag on, `beta_fix=0`, cooling on, MPI 16, and run through a=0.04752. Because nothing but line 388 touches the state, the trajectory should match 1767929 until the first replacement **[HYP, pending godfine1 audit]**. Compare the step-by-step `RAR_QUMOND_EVOLVE_END_V1` gas mass and `dt` against 1767929, then check the ledger through and beyond the old failure point.

No further runs are needed for the parent decision.

**A safe first gate can be uniform, gas-only, sources off, no cooling and no snapshots.** It isolates the hydro change. It cannot authorise the parent, which runs with cooling and depends on restart; Gate B covers those. Neither gate is scientific readiness.

## 6. Conditions that reject promotion

These numeric thresholds are my proposals; fix them before running.

- The flag-off run is not bit-identical to the current build.
- Any replaced cell has nonpositive or nonfinite `e_prim`, or `runtime:142` still fires.
- Mass or momentum is altered by the fix.
- MPI 1 and MPI 16 give different replaced counts, or ledgers that differ beyond a pre-declared roundoff tolerance.
- Gate B diverges from 1767929 before the first replacement.
- The rescue stops being rare: replaced leaf fraction above 1e-6 per step, cumulative injected energy above 1e-4 of total thermal energy, or replacements concentrated in the overdense cells that drive selection. Any of these means REVISE toward a calibrated beta.
- A kick changes internal energy beyond roundoff. Your existing figure of 4.34e-18 is the reference.

**Before cooling beyond Gate B, stars and multilevel use:**

- **Cooling:** how `cooling_fine` behaves for very cold rescued cells.
- **Multilevel:** an audit of the reflux of `enew`/`divu` and of `restrict_gas_and_ghosts`, plus one refined-mesh run with the ledger and MPI identity.
- **Stars:** positivity through `qumond_stellar_endpoint` and the same-time republish (`runtime:120-125`).
- **Restart:** one continuous-versus-restarted identity check with the fix on.
- **Calibration:** a beta fixed jointly for both arms, with the trigger fraction and injected energy reported per arm.

## 7. Unseen routines and missing information

- **Routines:** `godunov_fine`/`godfine1` and the LLF flux for `enew`/`divu`; the `set_unew` call site; `synchydrofine1`; `restrict_gas_and_ghosts`; `refresh_gas_and_gravity_ghosts`; `cooling_fine`; `diag_check_eint`; `qumond_stellar_endpoint`; `qumond_regrid_endpoint`.
- **Checkpoint:** the HDF5 writer and reader, and `qumond_checkpoint_source_mode`.
- **Defaults and allocation:** the default `beta_fix`, and where `enew`/`divu` are allocated.
- **History:** why the guard originally rejected `pressure_fix`.
- **LCDM arm:** its `pressure_fix`, `beta_fix` and `omega_m`.
- **Parent log:** whether 1767322 had any negative cells before a=0.04752.
