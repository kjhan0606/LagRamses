# Synchronized QUMOND restart after the accounting change

Grammar 1791699 used the 19-field [build](../peak_energy_build_1791684/)
and the same two decks as [1791645](../peak_pop_restart_1791645/).
The test used four ranks, enriched gas, star formation and an
adaptive mesh. Both paths contained the same 69 stellar IDs, stellar
progress records and grid topology at step 160. The largest normalized
force and gas density differences were 5.18e-14 and 1.36e-13.

The previous step in the three snapshots was exactly one less than
the current step. All five endpoint history values in summary.json
matched exactly. Both potential energy entries are zero in this box.
This tests synchronization and field reproducibility. A zero value
on both paths cannot test the potential energy integral or establish
physical energy conservation. No primordial restart was attempted.
