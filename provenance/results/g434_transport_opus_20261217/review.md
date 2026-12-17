# Audit: first-order LLF vs sound-speed-limited minmod (type 9) for the low-resolution QUMOND target-selection parent

No tools were used. Nothing below was executed; every statement is tagged **[code fact]** (visible in the supplied source/namelist), **[measured]** (a number in the supplied summaries/READMEs), **[inferred]** (my reasoning from those), or **[unknown]**.

---

## Q-GOAL — does this decision serve the ΛCDM vs QUMOND RAR and cosmological-galaxy goal?

**Partially, and only as pipeline enablement — not as science.**

Serves the goal: the parent exists to pre-select zoom regions, and an epoch-locked abort blocks the pipeline entirely. Getting a baryon-only QUMOND parent past z≈48.9 to a=0.05 with an *active* positivity gate, no floor, no pressure correction, mass conserved to 1e-14 and a clean MOND residual **[measured]** is a real unblock. Positions of several-cell peaks at z≈19 in a near-linear field are dominated by the ICs, not by the hydro scheme **[inferred]**, so a diffusive parent can still bracket a region.

Does **not** serve the goal in four specific ways:

1. **The fix is not the cure.** The failure is a dual-energy/hypersonic-cancellation failure (argued in Finding 1), and both passing settings work by adding entropy until the truncation error no longer exceeds the thermal energy **[inferred]**. `pressure_fix=.false.`, `T2_star=0.`, `smallc=1d-10` **[code fact]** leave no principled floor. Compton cooling toward z=19 drives T down further, so the margin shrinks as the continuation proceeds **[inferred]** — 1767322 is not safe merely because 16 steps passed.
2. **It degrades exactly the diagnostic being used.** Target selection uses Gaussian smoothing at 1, 2, 4 cells **[measured]**; first-order LLF's numerical diffusion is maximal at precisely those scales, and the step is cap-limited (`min_dt=max_dt=0.0425` **[measured]**), i.e. well below CFL, which is the regime of *largest* Rusanov dissipation per unit physical time **[inferred]**.
3. **It threatens branch fairness.** At 16³/32³, switching ΛCDM from minmod to the limiter moved the contrast vector by 17.55% of the limited increment and raised U(48)/U(start) from 1.558 to 2.215 **[measured]** — while the quoted QUMOND/ΛCDM contrast difference is sub-percent in the same table **[measured]**. The algorithm choice is larger than the claimed cosmological signal in that diagnostic. Astra's standing recommendation of "a common algorithm across branches" is still open **[measured, from the prior README]**.
4. **It is ahead of the declared order.** AGENTS sets controlled force tests → disc rotation curves and RAR residuals → cosmological galaxy formation. A 170 ckpc, star-free, baryon-only parent cannot test the RAR. This is target pre-selection, and should be recorded as such.

---

## Q-LEAN — smallest decisive next actions

Six items. Five are minutes of inspection; one is a single job. No new code, no new benchmark programme.

| # | Action | Decides |
|---|---|---|
| **L1** | `sha256sum` the executable used by 1767289, 1767318 and 1767322; confirm all three identical and that the embedded build identity is 668bc7de. Confirm 668bc7de is a descendant of c93b6519. `diff` the two namelists to confirm `slope_type` is the only difference. | Whether the 1.08e-5 rms-force difference is attributable to the limiter at all. |
| **L2** | Read 1767322's `&OUTPUT_PARAMS` **now**, before it finishes. | The gate namelist has `noutput=1, aout=1.1, foutput=1000000000, fbackup=1000000000` **[code fact]** — never reached, never dumped. If inherited, the continuation to a=0.05 produces **no snapshot and no restart point**, and cannot be used for target selection at all. Highest-value single check. |
| **L3** | Report particle count and total particle mass from the 1767289 header/log. `pic=.true.`, `nparttot=4194304`, single `initfile(1)='ic8'` **[code fact]**. | Whether any collisionless mass entered a run described as baryon-only. One number. |
| **L4** | One short paired gate over the *same* 16 steps reporting the existing `paired_sonic` budgets: ΔU_internal, ΔU_kinetic, total-energy residual, per-step min(e_int)/KE, and `RAR_SLOPE_COUNTS=1` activation rate at 256³. | Answers entropy/diffusivity, positivity *margin* (not just pass/fail), and whether type 9 is effectively first-order-in-velocity here, in one job. |
| **L5** | Re-run the identical failed interval with `pressure_fix=.true.` and second-order reconstruction (minmod or moncen, HLLC or LLF). It is a namelist flag in this build **[code fact]**, not new code. | Whether second order is recoverable, making both degraded candidates unnecessary. If it passes, this is the answer and L4's comparison becomes moot. **Note the type-9 guard forbids `pressure_fix` [code fact]**, so this path requires slope_type ∈ {0,1,2,3}. |
| **L6** | Before any further continuation, write one paragraph fixing (a) the single algorithm to be used on *both* branches and (b) the matching convention (matched a, matched proper time, or matched linear growth factor). | Prevents an uninterpretable headline comparison. Zero compute. |

---

## Ranked findings

**1 — The failure is a hypersonic dual-energy failure, and the evidence already proves it is not solver- or timestep-curable.** `godunov+sync` leaves one cell at ρ≈0.797, |v|≈2.1e-5, e_int between −9.9e-14 and −4.6e-13, before the cooling call, in all five failures; caps 0.085/0.0425/0.02125 fail at steps ~316/322/333 at "almost the same physical epoch"; HLLC, LLF and moncen all fail **[measured]**. Specific kinetic energy ≈ ½ρv² ≈ 1.7e-10, so the deficit is ~0.1–0.3% of the kinetic energy — far above double-precision cancellation, i.e. a *discretization* error in E − ½ρv² at Mach ≳ 30 **[inferred]**. Reducing dt reduces the absolute error and the physical work per step together, so the ratio is unchanged and the abort just migrates — exactly what the epoch-locking shows **[inferred]**. LLF/HLLC are positivity-preserving for *total* energy under CFL, not for the internal-energy residual in the hypersonic limit **[inferred]**; hence "recovery without a floor" is empirical over 16 steps, not a guarantee for the ~300 steps to z=19.

**2 — Type 9 is not "a less diffusive candidate"; it is first-order-in-velocity with second-order density/pressure/scalars.** The limiter fired on 99.86% of ΛCDM reconstructions **[measured]**, which is expected: in cold gas cs is tiny, so |Δv|_F > cs essentially everywhere **[inferred]**. The code rescales all nine velocity-slope components jointly by `alpha=sqrt(cs2/dv2)` and explicitly leaves pressure, density and scalar slopes untouched **[code fact]**. So the two "competing" methods are not independent: both suppress the velocity-slope-driven pressure error and differ chiefly in scalar/density reconstruction order. That is the natural explanation for the 1.08e-5 rms-force agreement **[inferred]** — and it means the agreement is *not* evidence of convergence. Corollary: joint limiting of shear as well as compression is more invasive than positivity requires.

**3 — The gates stored nothing, so the method comparison rests on two scalars.** `foutput`/`fbackup` = 1e9, no snapshots written **[code fact, measured]**. Power spectra, U, peak positions, tracer fields and per-step positivity margins cannot be recovered from 1767289/1767318 without re-running. Sixteen steps out of a 0.68 supercomoving interval, with rms force agreeing to 1e-5 **[measured]**, is a weak-discrimination result: two members of the same over-diffusive family can agree closely while both sit far from the converged solution.

**4 — For the origin tracer specifically, slope_type=0 is the worst available choice and type 9 the best.** Type 9 keeps minmod for passive scalars; slope_type=0 advects them piecewise-constant **[code fact]**. A 4-parent-cell tag sphere carried for hundreds of first-order steps smears numerically at the same rate as density, so the measured "gas-origin fraction in the registered final apertures" (jobs 1767354/1767367) would be dominated by numerical mixing **[inferred]**. Separately, a *forward* tag from a fixed sphere bounds contamination of the final aperture but cannot size the zoom's backward Lagrangian region — completeness needs the reverse mapping **[inferred]**. If the tracer measurement is to carry weight, it must run under type 9 (or minmod + pressure_fix), not slope_type=0.

**5 — Fairness is at risk now, not later.** Backgrounds differ by construction (Ω_m = Ω_b = 0.0493 here **[code fact]** versus the ΛCDM branch), initial amplitudes differ by ~two orders of magnitude, and proper times to matched a differ (7.784 vs 3.080 Myr to z=47) **[measured]**. The prior table shows the ΛCDM branch already produced its own negative cell **[measured, referenced]**, so it faces the same choice. Adopting first-order LLF on QUMOND alone, or comparing at matched a without a declared convention, makes the comparison uninterpretable regardless of how well either run behaves.

**6 — `maximum_relative_residual` is bit-identical (8.596689568046263e-13) across the two gates while `final_rms_force` differs.** **[measured]** The benign reading is that the maximum was attained at the restart step, where both runs ingest an identical field **[inferred]**. Confirm which step attained it, in one line, so this is not later read as independent verification of the MOND solve in both runs. Related: the run is uniform 256³ (16,777,216 leaves = 256³ exactly **[measured]**) with `m_refine=-1.`, `nexpand=2*0`, `nremap=0` **[code fact]**, so gravity goes through `use_fftw` on a uniform mesh. The clean residual therefore says nothing about the documented QUMOND AMR-boundary limitation, which returns the moment the zoom refines **[inferred]**. `interpol_type=0` **[code fact]** means prolongation will also be piecewise-constant when it does.

**7 — Cooling is configured but unexercised, and must not be recorded as validated.** `cooling=.true.`, `haardt_madau=.true.`, `metal=.true.`, `z_reion=8.5`, `J21=0.`, `cooling_varmax=4.0`, `self_shielding=.false.`, `neq_chem=.false.` **[code fact]**. The failure precedes the cooling call **[measured]**; the gates and the whole continuation to a=0.05 sit above z_reion, and with zero metals the metal channel contributes nothing **[inferred]**. So the only active channel through z=19 is primordial/Compton **[inferred]** — which, as in Finding 1, *worsens* the positivity margin. Record explicitly that `cooling=.true.` here is untested configuration.

**8 — Lower-priority robustness in the type-9 block.** `error stop` from one rank inside `uslope` will not raise a clean `MPI_Abort` and risks orphaned ranks on a long run **[code fact → inferred]**. `get_environment_variable` is called inside the per-vector slope path **[code fact]**, i.e. in the hot loop; acceptable for short gates, not for a production continuation.

---

## What the supplied evidence cannot establish

- **Accuracy of either method.** No power spectrum, no fixed-wavelength refinement comparison (Astra's open item), no local force-convergence test, no snapshot. The 1.08e-5 rms-force agreement establishes mutual proximity over 16 steps, not correctness.
- **Energy and entropy accounting at 256³.** Only mass is reported. ΔU and the total-energy residual for these gates are **[unknown]**; the 1.44× internal-energy inflation seen at 16³/32³ **[measured]** indicates the mechanism but not the magnitude here.
- **Positivity margin and durability.** Pass/fail over 16 steps is reported; min(e_int)/KE per step is **[unknown]**, so there is no measure of how close the recovered runs ran to the gate, nor any basis for extrapolating to z=19.
- **Build identity.** No checksum, no embedded-revision record, no `ldd`. That the type-9 gate ran at all does prove the binary contains c93b6519's code and satisfied its 3D/CPU/MUSCL/LLF/no-pressure-fix guard **[inferred]** — useful, but it does not prove the *other* gate used the same executable.
- **That the parent is collisionless-free.** Not reported.
- **Whether 1767322 will produce usable output.** Not shown.
- **Any galaxy, halo, mass, collapse time, or ΛCDM-vs-QUMOND physical difference.** A several-cell-smoothed δ≈0.15 at z≈49 **[measured]** is a linear perturbation. The READMEs state this correctly; keep it stated.
- **Covariance under the periodic origin.** Job 1767144 is the right test and its result is **[unknown]**. If peak coordinates are not covariant, target selection fails irrespective of solver.

---

## Recommendation

**Yes — an active first-order parent can provide *provisional* target identification, under four explicit restrictions, and only after four verifications.**

Restrictions: (i) coarse region/position only, at ≥2-cell smoothing; (ii) positional uncertainty quoted as no better than the smoothing scale combined with the measured 2.45-cell IC-to-z49 displacement **[measured]**; (iii) no use of amplitudes, enclosed masses, collapse times, origin fractions, or any cross-cosmology difference derived from this parent; (iv) the selection is labelled provisional and is re-confirmed on whatever scheme is finally adopted for both branches, before the zoom ICs are cut.

Verify first: **L2** (the continuation actually writes a snapshot), **L3** (no collisionless mass), **L1** (one binary, one namelist difference), and the 1767144 translated-IC covariance result.

Do not promote the first-order setting beyond this. Run **L5** — `pressure_fix=.true.` with second-order reconstruction over the identical failed interval. If second order survives with the standard dual-energy treatment, the entire first-order-versus-type-9 question dissolves and the parent can be rebuilt on a scheme that is also usable, unchanged, on the ΛCDM branch. That is one job and it is the cheapest path to a defensible answer.
