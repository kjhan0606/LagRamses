**Verdict: proceed with the experimental test. Nothing blocks the test itself; admission depends on the conditions below.**

## Q-GOAL
Aligned and on the critical path. With no global metallicity floor, a zoom starting from pristine gas necessarily forms zero-metallicity stars, and production needs both multiple ranks and restarts. The change extends admission without touching yields.

One gap against the matched-comparison goal: the test covers one arm only. Admission should name the arm tested. The ΛCDM arm (CDM particles, MOND force off) inherits it only if it takes the same composite route.

## Q-LEAN
One fresh four-rank run plus one restart from it is enough, with no additional serial-versus-MPI gate. Take the checkpoint when some populations are mid-return and others have not yet reached 2.731 Myr. That single checkpoint covers both continuation and onset after restart. Your per-transaction fallback for stochastic divergence is the right test.

## Conditions to admit
1. **Bitwise interval continuity per star ID.** The first post-restart `previous_age` must equal the last committed pre-checkpoint age exactly, with no gap or repeat. Cumulative returned mass, energy and element receipts per ID must agree between fresh and restarted runs.
2. **At least one cross-rank deposition.** At least one positive return must land in a cell owned by another rank. The per-transaction row difference is local, so closure there has to be shown after the reverse exchange, in global gas plus stars and in thermal energy. With only eight returning slots this may not happen; if so, record the MPI deposition path as untested and do not admit.
3. **Primordial identity in the checkpoint.** `RAR_POPIII` is compile-time and source mode 127 may not encode it. Record and check the primordial model identity (lifetime table, 100 solar mass limit, dispatch metallicity) and the experimental opt-in itself. Otherwise a different build can resume primordial populations.
4. **Fail-closed admission.** Keep `nrestart==0` for the native and serial branches. The new branch needs the restored synchronized schema-2 checkpoint, a COMPLETE marker, cloud metadata recorded (never the legacy empty-roster receipt) and matching rank count. A non-matching restart with zero-metallicity stars must still abort on all ranks.
5. **Log integrity.** `RAR_POPIII_V1` currently prints the slot, not the ID. Four ranks writing about 90k records to stdout can interleave mid-line. Use per-rank files or verify record counts before trusting the join.
6. **Tolerances.** The earlier restart agreed to about 1e-13, not bitwise. Compare physical quantities per ID at that level, but require exact matches for IDs, stored progress, step, generation and RNG state.

## Limitations to state
- Fixed rank count only; no repartitioned restart.
- No transition to small positive metallicity unless an enriched birth occurs in this run. That transition matters for the zoom and is the first thing to exercise next, ideally by extending this run.
- No sink or black hole interaction with primordial remnants.
- The synthetic dense box tests transfer accounting only. It does not test potential energy (zero here), multi-node behaviour or long-term fidelity.
