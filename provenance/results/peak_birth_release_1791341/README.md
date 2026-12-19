# Earlier dense gas refinement allows stellar births

Two four-rank QUMOND runs began with the same synthetic gas distribution
at z = 49, 1016 leaf cells and a force rms of 0.00034304451 in code units.
Both used a fixed stellar and sink cloud side of 1/64 box length, two
L7 cells. At birth the cell must have level >= 7 and mask fraction > 0.5.
The only difference between the two decks is nlevel_collapse. With ICs
through L5, a setting of one frees the L6 parent to refine if the gas
reaches eight reference masses. The ordinary cooling restriction still
applies above L6. The two runs reached the same a at every interval.

| End of interval 8 | Default (0) | Earlier (1) |
|---|---:|---:|
| Highest level visited | 6 | 7 |
| Final leaves | 1205 | 4194 |
| Stars | 0 | 372 |
| Black holes | 0 | 0 |
| Stellar mass in box units | 0 | 0.00120203 |
| Largest mass discrepancy in box units | 0 | 1.55e−15 |
| Maximum relative gravity residual | 9.999e−10 | 9.643e−10 |

The first stars appear after the second update. The birth records
independently identify the parent level and gas debit of each particle.
All stellar births are on L7. The maximum normalized change in any of
the 19 gas inventories across regridding is 2.97e−16 or less.

This experiment uses elevated star formation efficiency (0.3), a low
density threshold (0.01 per cubic centimetre) and no overdensity
threshold. It is a controlled test of the numerical restriction.
The interval cap of 0.01 gives one fifth of the intended duration of
[1791334](../peak_birth_release_1791334/) in eight steps. It ends before
the time of the failure there. The result does not establish later
stability or validate a galaxy formation model. No snapshots or backups
were written.
