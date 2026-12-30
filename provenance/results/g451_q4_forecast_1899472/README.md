# G451 continuation from redshift 39

On 30 December 2026 at 16:11 KST, [Grammar](queue.txt) listed job 1899452 as pending on jobs 1891436 (resources), 1890199 (paired measurements) and 1804899 (mass history). The controller uses revision `b831687570675075ffda74381d7bd7932fa02bad`. Its stored script agrees with the one run in [test 1899441](../g451_ranked_1899441/). The earlier test 1899430 stopped at a missing import in the test driver. Neither test submitted a hydro job.

## When the larger allocations can run

Jobs 1804895 and 1804893 will first reach redshift 39 on 8 and 16 ranks. They keep all their previous dependencies. The [new controller](../../tools/g451_ranked.py) will check the two outputs and their parent runs, force and stellar metadata, timing, memory, storage and single-output schedules. The native route requires a gas state without stellar or sink history. A change in that population requires another review.

If both cases pass, the controller will submit 32 ranks at 8 GiB each for ΛCDM and 64 at 6 GiB each for QUMOND. Each run will read output 5, redistribute the domains in memory, and write output 6 at a = 1/30. Both jobs depend on the controller completing successfully. Only after both jobs and the paired analysis succeed can the next planner use their measured rates and peak memory to schedule output 7 at a = 1/25. It will then use the same rank counts and saved domains. The verified decks keep one scheduled dump per model per interval, with foutput and fbackup at 10⁹. The two latest reference sizes are 17,016,522,480 bytes and 10,865,654,568 bytes. At that size both intervals would use about 52 GiB in total. The controller recalculates sizes from the actual inputs. It records the effective paths and hashes before either executable starts.

The original planning jobs 1892584, 1893177 and 1898584 have the extra dependency `afternotok:1899452`. They can proceed on their own checks if this controller fails. On success, Slurm can cancel these unused jobs because all three specify automatic cancellation of invalid dependencies. No running job or previous science output changed. Failure of a later integration requires inspection of that job. The standby condition applies only to the submission stage.

## Conditional elapsed time

The [update at step 713](forecast.json) puts ΛCDM at redshift 51.653. The last 4, 12 and 141 updates imply 58 further updates to the QUMOND epoch at redshift 48.982. For the current allocation this gives 19:35–19:40 KST on 30 December. Both redshift-39 jobs would finish around 15:24–15:29 KST on 31 December if they start as soon as the input becomes available. The 16-rank QUMOND job sets that time.

The [scheduling test](../g451_ranked_1899441/ranked.json) uses example headers and measurements from earlier epochs. Its estimates exclude queue delays, analysis jobs and changes in refinement or solver cost.

| Redshift 39 to 29 | Previous ranks | Increased ranks | Allowance for slower progress |
| --- | ---: | ---: | ---: |
| ΛCDM (8 → 32) | 19.76 h | 7.07 h | 13.48 h |
| QUMOND (16 → 64) | 22.33 h | 6.37 h | 28.18 h |

The estimate scales the old step cost by the slowest of three high-rank timings divided by the fastest low-rank timing. It keeps the full startup and output costs. The last column allows for just half that reduction and multiplies by the largest earlier ratio of measured to forecast duration, with a minimum factor of one. The predicted advantage on the critical path is about 15 hours if both branches start together. Queue delays can consume the gain. The controller will recalculate these numbers at redshift 39.
