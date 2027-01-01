# G451 stellar-frame momentum analysis on Grammar

Planning job 1917396 uses lagRamses revision
376af0381073a07b38da6a467d8c59c11ef0daed. The planner waits for
the two L13 writers at the first common redshift, job 1915476
for ΛCDM and job 1915477 for QUMOND. Each later paired analysis
uses the stellar frame when an eligible association is present.
The momentum analysis samples 0.25 and 0.5 proper kpc above and
below the stellar midplane. The [native replay](../g451_vertical_momentum_1917335/)
checks the gas measurement and AMR coverage before stellar birth.

| Comparison redshift | Registrar | L12 prerequisite | L13 planner |
| --- | --- | --- | --- |
| 71 | 1917398 | 1915742 | 1917396 |
| 49 | 1917400 | 1916557 | 1917396 |
| 39 | 1917402 | 1916930 | 1917396 |
| 29 | 1917404 | 1916930 | 1917396 |

The registrar at redshift 29 follows the completed L13 review at
redshift 39. If the L13 pair reaches the projected low-acceleration
criterion at redshift 39, the redshift-29 registrar ends without
submitting an L12 pair. The [redshift-29 validation](../g451_z29_resolution_1917360/)
records the shared initial conditions and the scheduler fixture.

Fifty-two regression tests passed with the selected source.
Each registration passed the Slurm preflight. The five replacement
jobs were checked against the existing prerequisites before the
superseded pending reservations were cancelled. The
[live check](live.psv) records the two writers and the five new
dependent jobs pending on Grammar. The [submission record](accounting.psv)
records the pinned source, script paths, and job arguments.
