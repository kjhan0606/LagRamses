# Initial guesses for a future Group 451 restart at redshift 39

Grammar job 1860975 checked the [solver selection](../../tools/g451_remap_restart.py)
and the two [example schedules](schedules.log) at revision
9097d7ba63ce0f91be3aa74e9ed33c5fb108015e. The test used the
[scheduled redshift 39 inputs](../g451_z39_1804886/), example
particle counts and the actual executables and logs from
[job 1860437](../g451_regrid_1860437/). The test ran no simulation.
No redshift 39 checkpoint was available.

The launcher keeps the production solver by default. For a future
Group 451 QUMOND restart from redshift 39 to 29, the final option
`--remap` after the model argument requests the tested initial
guesses. The option leaves the residual tolerance and the physics
unchanged. The first two columns below describe the example inputs
and the decision in the [test record](selection.json).

| Input | Decision | Log used to test the numerical checks |
| --- | --- | --- |
| No particles, stars, births or sinks | Remap | Trial from 1860437 |
| Active stars | Production | Reference from 1860437 |
| Active sinks | Production | Reference from 1860437 |
| Earlier stellar birth | Production | Reference from 1860437 |
| Changed output count, starting epoch, parent executable or trial build | Reject each input | None |

The log checks reproduced the iteration counts, residuals, phantom
imbalance and number of predictions in both benchmark runs. Each log
covers four updates of gas before star formation. The examples with
stars and sinks test only the executable choice.

Both example schedules read output 00005 and request one new
snapshot at scale factor 1/30 with no backup. The actual decision
requires the completed redshift 39 pair and the measured step costs
from both models. The [time budget](../zoom_z39_budget_1805252/)
must account for further changes in the mesh and time steps.

## Queued production runs

On 27 December 2026 the scripts stored by Slurm matched the original
Git revisions byte for byte. Neither submitted revision enables the
new option.

| Grammar jobs | Revision | SHA-256 of the submitted script |
| --- | --- | --- |
| 1804835, 1804836 | b5ace98b12f179c2001c85749f9c21247d74d39c | 1a6bf221b08d4a58c0f230c0d2568bf7a6ab36e0a42246db15b552d79e7eefbb |
| 1804893, 1804895 | 0f94734c98e34b804c43d216366280fd8039a6d2 | 330186bfb5b95e154576ce8329ea92d178e0f6f1b2b171b8bf9222a005a3026d |
