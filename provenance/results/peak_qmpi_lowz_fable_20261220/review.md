**Verdict: approve the bounded opt-in diagnostic, with the conditions below. This is not approval for production use.**

**Q-GOAL.** Aligned. A star at Z≈1.6e-19 aborting the run blocks any enriched zoom, so a restart-safe path through it is on the route to matched ΛCDM/QUMOND runs. The floor itself is not the effective model. A Z~1e-19 star is physically Pop III, yet it would receive enriched-table yields while Z=0 receives primordial ones. Production needs a declared critical-metallicity transition, which is a separate model decision.

**Q-LEAN.** One pair, reusing the 1791736 comparator and the failing boundary placement:
- **Pair:** run floor-on fresh past step 194, checkpoint once the step-193 star (ID 94) is actively returning, and compare the continuous and restarted suffixes.
- **Rejections:** add two init-only restarts with the policy switched each way.
- **No extra control:** the existing abort is the floor-off control.

**Technical concerns**

1. **Guard conflict.** `primordial_mpi_endpoint()` requires `.not.lowz_table_floor_enabled`. Combined as written, every Z=0 star fails with source code 5. Relax it only inside the eligible schema-2 path.
2. **Init ordering.** The `nrestart/=0` → 192 check runs at stellar init. Confirm the checkpoint eligibility flags (`qh_checkpoint_restored`, sources=127, cloud recorded) are known by then. If not, defer the check and fail closed.
3. **Identity.** The `[13,1,lowz_table_min]` extension must be compared by exact length and value. Otherwise a floor-off reader could accept a floor-on checkpoint by prefix.
4. **Element accounting (main blocker to watch).** Yields at Zmin for a star with true Z≪Zmin may return metals the star never contained. Measure per-event returned metals against the true birth composition and report the excess as a declared bias. The gas-plus-star total can close while this is still wrong.
5. **Progress across the checkpoint.** The abort was "previous cumulative failed". Stored per-ID progress must be recomputed under the same floored lookup on both sides. Require bitwise progress and indtab continuity for ID 94.
6. **Global versus local evidence.** Prior returns were all on rank 3 with local receivers. Log depositing rank and receiver owner per event. If fewer than two ranks return, the claim stays local. Do not infer off-rank receipt from a global inventory match.
7. **Notice coverage.** `RAR_LOWZ_TABLE_FLOOR_APPLIED_V1` prints only on `myid==1`, and the failure was on rank 3. Flag floored events in the existing receipts instead.
8. **Origin of the trace metals.** Confirm the 1.6e-19 is advected Pop III ejecta, not a round-off artefact.
9. **Persistence.** Saved `zp` and gas metallicity must stay unfloored, checked bitwise.
