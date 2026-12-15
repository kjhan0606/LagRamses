# Rejected Group 434 twelve-step evolution

The eight-rank MPI step 1753530.0 exited 0 after 3 h 52 min 35 s.
The batch audit and adaptive audit 1753583 both rejected the run.
The dependent elapsed-time job 1754814 was cancelled. Grammar 1755425
ran the separate failure diagnosis at 4550307 on the pinned, unedited log.
No physics validation or restart is released.

At the last L8 update, step index 11, ranks 6, 4, 1 and 5 respectively
reported 1, 2, 2 and 1 leaves with negative internal energy density.
The lowest reported value was −7.619e−13 in code units. The check follows
set_uold and the gravity half-kick and precedes restriction and cooling.
The L8 cooling summary reports zero nonfinite updates over 16,736,467
leaf updates. That does not establish positive input temperatures or
a conservative recovery in those six cells. No coordinates or donor
energies were recorded. The location relative to the zoom target is unknown.

The elapsed time from z=99 to z=28.38994 was 90.806936 Myr versus
90.806740 Myr from the flat matter plus Lambda age with the same unit
convention. There were 62 level-13 thermal calls. The largest single
interval discrepancy was 0.0561 percent or less. Synchronized post-cooling
gas and DM mass drifts relative to the first step stayed below 1.2e-13
and 4.9e-12 respectively. These are separate checks on a rejected run.

For a replay record the leaf identity, position, refinement mask, total
and kinetic energy and dual-energy state before and after set_uold,
the gravity kick and cooling. Preserve the rejection on any negative
state. Halving the Courant factor without matching the final expansion
factor would test a shorter physical interval.

[Negative cells by rank](negatives.txt) · [Mass and level counts](adaptive.json)
· [Clock comparison](clock.json) · [Launch configuration](../lcdm_g434_twelve_1753530/launch.md)
