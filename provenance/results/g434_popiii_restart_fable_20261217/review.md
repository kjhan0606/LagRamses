Reviewed from the excerpts only; nothing was executed or inspected in the repository.

## Q-GOAL
**Yes, but only instrumentally and only for the LCDM arm.** A long zoom cannot run without restarts, and today any `rar_adaptive_birth` checkpoint is refused at restart, with or without Pop III. In a `RAR_POPIII` build, any Z=0 star that reaches the source branch after restart will abort with code 55, because `source_ierr=5` is preset and `p3_source` is skipped.

It does not advance the QUMOND arm, which uses the composite path without `RAR_POPIII`. A pass must not be read as programme-level restartability, nor may it gate the QUMOND side.

## Q-LEAN
The smallest test that changes the decision is two jobs, preceded by a static check that costs no job.

0. **Static check:** list everything set only under `nrestart==0` (`init_cosmo`/`init_file`) that the birth map or Pop III path reads. If something is not persisted, fix or stop before running.
1. **Continuous reference:** run it with the new test build.
2. **Restart leg:** same build, from the existing snapshot.

The decision is whether the persisted state suffices, so the guards were merely conservative, or which state is lost. MPI, multiple seeds and longer runs are not needed for that.

## Verdict on the design
It is sufficient to try, with the amendments below. One internal contradiction needs fixing: "exact same executable" cannot hold, because the restart leg needs the new build. Run both legs with the new build and tie the reference back to job 1766951.

## Missing restrictions
- **`.not.use_mond` is not enough.** The baryon-only composite control presumably also has `use_mond` false. Add `.not.qh_evolve` (not `qh_requested`), `ncpu==1` and `.not.cr_enabled` to the relaxed branch.
- **Boolean structure.** The current `nrestart==0` conjunct covers both the adaptive-birth and the composite alternatives. Relax it only inside the `rar_adaptive_birth` alternative and leave the composite alternative untouched.
- **Birth-map guard.** Drop only the `nrestart/=0` term; every other namelist and IC check must still run on restart.
- **No checkpoint identity.** The header shown records nothing about `rar_adaptive_birth`, `rar_birth_cut`, `ivar_refine` or the Pop III model. For this test, have the harness diff the namelists and check `stellar_source_model_values`; promotion needs a header attribute.
- **Undocumented rationale.** The comment explains the fresh-mesh restriction only for the composite PIC path. Find out why the adaptive-birth branch had it before concluding it was conservative.
- **Visibility.** Print the test flag in the startup banner and log the binary hash.

## Hidden invariants
- **`nlevelmax_part`:** in the excerpts it is written and restored only under `qh_evolve`, and `init_cosmo` is skipped on restart. If the fixture is non-composite and anything reads it, it is undefined after restart. This is the most concrete risk I see.
- **`texp`:** the non-composite path stores no proper time, so it is rebuilt from `t` and the Friedmann table. The composite path's 32-ulp check suggests this can differ at ulp level. Since `age_code = texp - tpp`, print `texp` to 17 digits at the dump and after restore.
- **Vacuous pass:** the Pop III branch is reached only if `should_deposit` is true and `mp0>0`. Count `p3_source` calls and summed returned mass over the resumed steps in both legs; zero means the test proved nothing.
- **RNG:** confirm which counter is used (`nstep` or `nstep_coarse`; both are restored) and that no saved seed state exists. Any stochastic element in `p3_source` must depend only on persisted particle state.
- **Ordering:** restore repacks particles and grids, so deposition order and the Poisson initial guess may differ. Expect solver-tolerance gas differences and possibly permuted IDs for newly formed stars. Match gas by cell position and new stars by (`tpp`, position) as well as ID.
- **`uold_18`:** it carries the birth map and must round-trip exactly.
- **Threads:** use the same `OMP_NUM_THREADS` in all legs, since the source code has OpenMP regions.

## Staging the reference
- **Schedule:** keep the original output schedule unchanged and raise only `nstepmax` to the next natural trigger. Add no new `aout`/`tout` entries, since I cannot see whether this branch trims the step to land on them.
- **Namelists:** the two legs should differ only in `nrestart`.
- **Reference outputs:** the reference rewrites step 3 and writes the matched step. Diffing its step 3 against the existing snapshot gives build equivalence and the run-to-run noise floor.
- **Storage:** this means three snapshots, about 133 MB, which is above your 100 MiB assumption but inside the 512 MiB reserve. If you hold to one snapshot per trajectory, the step-3 check falls back to log lines at printed precision.
- **Per-step check:** compare `dt`, `t`, `aexp` and star count for steps 1–4 against the 1766951 log. A step-4 `dt` mismatch in the restart leg is the earliest sign of lost state.
- **Counters:** check `iout` and `ifout` after restore, because `iout` is recomputed from the namelist.

## Stop conditions
- **Numerical:**
  - any deposit `ierr` (40–84) or non-finite value;
  - restored star count not 75, or `mp0`/`indtab`/`tpp`/`metallicity` not identical to the file;
  - `indtab` decreasing, or `mp > mp0`;
  - mass or tracer budget change differing between legs beyond the noise floor.
- **Bookkeeping:**
  - judge success by a positive completion marker, not exit status, since `clean_stop` returns 0;
  - use a new run directory and refuse to start if it exists;
  - expose the source snapshot read-only, because a symlinked `output_NNNNN` could otherwise be written into;
  - cap the snapshot count and walltime;
  - use a `RAR_`-prefixed job name and an `OWNER.txt`.

## What the result can establish
- **Pass:** for this one-rank Newtonian fixture over a few steps, the persisted state resumes Pop III release and birth selection to within the measured noise floor.
- **Fail:** it names the specific state that is lost.
- **Neither:** nothing about MPI or load balancing, the composite or QUMOND path, the low-Z floor, restarts at other evolutionary phases, or the correctness of the Pop III model itself.
