# Plan review: stellar sources for births with 0 < Z < Zmin

**Verdict:** adopt A as the opt-in, labelled diagnostic, keep C as the default, do not build the linear mixture, and hold B back as a sensitivity variant. A is a bookkeeping-safe continuation of the enriched model, not a physical statement about stars at Z ~ 1e-12. This rests only on the excerpts; nothing was run.

## Q-GOAL
A is aligned as an enabling piece, not a science result. A run from Z=0 gas with `RAR_POPIII` will generically form stars in the numerically diluted fringe of the first ejecta, and today that aborts with 53. Some rule for the interval is therefore a real prerequisite for that configuration.

A behaves as a source-side floor: the yield query sees Zmin while gas chemistry, cooling, `zp` and the initial conditions stay untouched. That keeps the PopIII footprint (about 5×10⁴⁹ erg per Msun, several times an enriched population) as small as possible in the LCDM versus QUMOND differential.

## Q-LEAN
One flag, one clamp, one two-leg job and one extra fixture. Apply the clamp once, where `population%birth_metallicity` is set in `deposit_one_star`, so every downstream consumer sees the same value. Take the clamp value from `table%hm_z` itself, not the literal `1e-11`, because the bracket code compares nodes by exact equality. No new per-particle state is needed: clamped stars remain identifiable afterwards by `zp < Zmin`.

## Evaluation of the candidates

| Candidate | Jump located at | Bookkeeping | Restart | Verdict |
|---|---|---|---|---|
| A, enriched at Zmin | Z = 0⁺ | Unchanged single ledger; SNIa on | No new state | Adopt, opt-in |
| B, primordial below Zmin | Z = Zmin | Coherent; SNIa off | Inherits `nrestart==0`, exit 55 | Sensitivity only |
| Linear mixture | None | Two IMFs, fractional SNIa | Touches restart reconstruction | Reject |
| C, fail-closed | n/a | n/a | n/a | Keep as default |

- **Discontinuity at Z=0:** A does not remove it. Births in untouched gas and births in gas with arbitrarily small contamination differ by a factor of several in supernova energy, and in IMF, return fraction and SNIa. Under A the PopIII domain is "gas never reached by any advected metal", which shrinks at the grid signal speed and so depends on resolution and timestep. B moves the jump to a table edge, which is more robust numerically but equally uncalibrated.
- **Physical calibration:** none for either. Published critical metallicities lie many decades above 1e-11, so stars in this interval are physically closer to B. A's justification is continuity with the model's existing convention of an enriched IMF down to Zmin. A physical transition would be a separate, declared operator decision.
- **Linear mixture:** the cumulative states are linear, so it is formally possible, but each particle would be two populations with different IMFs and lifetimes. SNIa would need fractional scaling in the event count, the available mass and the prior-return reconstruction (codes 73, 74, 83). Linear weighting in Z over this interval has no physical meaning.
- **Mass and element accounting under A:** total mass closes exactly, because the return is debited from the particle. The table returns the Zmin birth pattern rather than the true one, an error of at most Zmin × returned mass, about 1e-9 of the yields. Gas-gain versus transaction budgets are unaffected.
- **Time history:** `zp` is immutable and the clamp is a pure function of it, so the cumulative increments telescope.
- **Restart:** consistent by construction, provided the flag and the table are identical across the checkpoint.

## Smallest tests
1. **Zmin fixture, flag off:** the same fixture with initial Z equal to the lowest table node must complete with no source errors. The interval between Zmin and 2^-26 has never been exercised, and A evaluates at its lower edge.
2. **2^-40 fixture, A on:**
   - It completes with zero PopIII transactions and `zp` bitwise unchanged at 9.094947e-13.
   - Gas plus star mass closes to roundoff, and each element's gas gain equals its summed transactions.
   - Per-particle return per unit `mp0` at equal age matches test 1 to 1e-12 relative.
3. **Restart leg of the same job:** checkpoint mid-run and restart. Per-particle `mp` and `indtab` must match the continuous run within `source_tolerance`.

In the first star-forming run, also record birth mass in the three classes Z=0, 0<Z<Zmin and Z≥Zmin. This is a measurement, not a gate. As a suggested threshold (mine, not derived), if the middle class exceeds about 1% of stellar mass formed, run B as a sensitivity variant or bring the transition to an operator decision.

## Stop conditions
- Test 1 fails: A has no valid evaluation point, so C stands.
- A PopIII transaction occurs for `zp > 0`, or any `zp` is modified.
- Codes 53, 73, 74 or 83 appear with A enabled.
- An element budget mismatch exceeds roundoff.
- The flag or table differs between a checkpoint and its restart.
- A is enabled in a current production binary, or is used to justify changing `zp` or the initial composition.

## Assumptions
- Source code 3 is the provider's domain rejection.
- `zp` is never altered after birth, and star particles do not merge.
- Particle I/O is double precision. In single precision a tiny `zp` could flush to zero and flip the branch on restart; the existing guard would then exit 55 rather than fail silently.
- Other providers (AGB, lifetimes, the SNIa delay-time distribution) accept Zmin, which test 1 verifies.
- Four steps exercise the domain checks but not the full return window.
