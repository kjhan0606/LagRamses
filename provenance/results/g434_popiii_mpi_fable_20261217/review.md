# Plan review: RAR_POPIII in MPI QUMOND and across restart

Verdict: the plan is not ready for production. The unmodified RAR_POPIII binary can answer the MPI question, but it cannot survive a restart by construction. This review rests only on the excerpts; assumptions are listed at the end.

## Q-GOAL
The alignment is partial. The comparison needs some route from Z=0 gas to the enriched yield table, because the no-POPIII binary fails with code 53 on a primordial star. RAR_POPIII is one such route, but it is an enabling piece, not a science target, and it carries two risks for the differential comparison:

- **Energy normalisation:** Salpeter mass-normalised over 10–100 Msun gives about 0.045 events per Msun, so about 5×10⁴⁹ erg per Msun formed. That is several times a standard enriched population. Every star up to 100 Msun gets 1.2×10⁵¹ erg, including masses where the yields imply heavy fallback.
- **Model dependence:** first-star sites and timing differ between LCDM and baryon-only QUMOND, exactly where the MOND cosmology is least specified. An LCDM/QUMOND difference could then be set by PopIII feedback strength rather than gravity.

A uniform initial metallicity floor at or above the table minimum, identical in both models, is the more controlled baseline. Your low-Z control already ran with the current binary. I would make the floor the production baseline and keep PopIII as a sensitivity variant.

## Q-LEAN
One job with the new binary covers the MPI question. No new gate programme is needed.

- **Setup:** the existing small primordial fixture, QUMOND, adaptive-birth branch, about 4 ranks, run past the 10 Msun lifetime (about 20 Myr of stellar age).
- **Checkpoint:** write one mid-window, while primordial stars have partly committed progress.
- **Restart leg:** restart from that checkpoint with the same binary. The expected result is exit 55, which confirms it fails closed rather than silently dropping returns.

Do not compare 1-rank and N-rank runs bitwise, because stochastic births will differ. Judge by closed-box budgets instead.

## Can the existing source run in MPI QUMOND?
- **Non-adaptive branch:** no. `ncpu==1` fails, so the first primordial return gives code 55. This is by design, not a bug.
- **Adaptive-birth branch:** it will be admitted, but nothing in the evidence supports it yet. `rar_adaptive_birth` bypasses the `ncpu` test and also every `qh_*` and sink consistency test. Confirm that bypass is intended.

`p3_source` itself is a pure function of birth mass and the two ages, so it is rank-independent. The MPI risk lies in the particle state and the deposit:

- **Particle state:** `mp0`, `zp`, `tpp` and `indtab` must travel with the particle through rank migration and load balancing. Single-rank runs cannot expose a failure here.
- **Deposit:** it must land in an owned cell, with boundary updates afterwards.

Evidence that would be sufficient:

- At least one primordial star demonstrably migrates between ranks mid-window.
- Gas plus star mass is conserved to roundoff.
- For each tracked element and the untracked bin, the gas gain equals the summed transactions.
- Injected energy equals events × 1.2×10⁵¹ erg.
- Each primordial particle ends at `mp0 × (1 − cumulative return)`, with no codes 40, 60, 72, 73 or 74.

The existing 4-step and 7-step runs probably do not cover the full return window. Check that they contain nonzero returns at all.

## Restart
With `nrestart==0` in place, any Z=0 star present after a restart yields code 55 indefinitely, even after its returns are finished. Production with checkpoints is therefore impossible with the unmodified binary.

The ledger design looks restart-compatible in principle. It combines a cumulative budget with the persisted `mp` and `indtab`, and exact zero survives I/O. The open question is what the guard protects. Its comment refers to the PIC baryon mesh, not the source.

Relaxing the guard is your decision. Take it only after:

- identifying which mesh state is not checkpointed;
- confirming the adaptive branch does not use that state;
- showing that a continuous run and a restarted run give identical per-particle cumulative returns for stars born before the checkpoint.

## Physics uncertainty versus bugs
- **Physics, declare and do not gate:** the IMF range, uniform explosion energy, no pair-instability supernovae, the implied remnant mass, thermal coupling, and the artificial density threshold.
- **Untested implementation gap, the most important one:** births with 0 < Z < Zmin. This is the generic state right after the first enrichment, and no run has exercised it. It may return code 53 even with PopIII enabled.
- **Negative Z:** if advection produces a negative Z, the result is code 49.

## Stop conditions
- Any code 55, 53 or 49 in a production configuration.
- Code 73 or 74 after migration or restart.
- An element budget mismatch above roundoff.
- A primordial particle that still has living mass after the window.

The running no-POPIII zooms will exit 53 at the first primordial return if their gas is strictly metal-free. That is the known limitation, not a new failure.

## Assumptions
- A nonzero `ierr` aborts the run.
- The deposit goes to a single owned cell.
- Births are stochastic and rank-dependent.
- The lifetime table spans roughly 3–20 Myr.
