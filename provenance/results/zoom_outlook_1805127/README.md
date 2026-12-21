# Remaining time to the next output in the 100 comoving Mpc/h runs

Grammar job 1805127 sampled completed coarse updates on 22 December 2026 at 01:47 KST. The three integrations use the 100 comoving Mpc/h box. The six candidate galaxy regions use a separate 25 comoving Mpc/h parent. The table gives redshift at the last completed update, wall time from that update to the start of the next scheduled output, and time left in the allocation at sampling. The two projections use the median over four and twelve recent step intervals.

| Run | Update | Redshift | Projected hours (4 / 12 intervals) | Remaining allocation (h) |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM 1793735 | 332 | 73.14 | 2.24 / 2.23 | 28.99 |
| QUMOND 1793734 | 259 | 75.97 | 20.38 / 20.47 | 28.85 |
| QUMOND level-14 control 1796620 | 201 | 80.85 | 12.90 / 12.90 | 33.59 |

The [earlier sample](../zoom_outlook_1804380/) gave QUMOND projections of 23.12 and 5.41 hours. The longer window previously mixed two regimes across the change in refinement at update 249. Both windows now give a median of 250 summed solver iterations and about 20 minutes per update. The longer-window projection leaves about 8.4 hours before the allocation ends, provided subsequent steps take comparable wall time. Snapshot I/O and validation require additional time.

ΛCDM has a scheduled output at scale factor 0.01387312356273937. The QUMOND run writes at coarse step 320. Checking both actual snapshot times is necessary before treating the two as a matched-redshift pair. No new hydrodynamic snapshot was written by this diagnostic. The CSV files contain the measured trajectory up to each archived log prefix.
