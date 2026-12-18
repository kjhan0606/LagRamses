# Gravity comparison for the l_PP startup

Grammar 1775649 replayed the existing Group 434 summaries from
[1764987](../g434_newton_gravity_control_1764987/README.md) and
[1764143](../qumond_g434_adaptive_1764143_1764313/1764143/summary.json).
At revision a4426eaf, every value in comparison.json agreed with
expected.json. The ratios 33.96267 and 34.11565 refer to volume-weighted
RMS acceleration in the earlier four-step Group 434 run. The energy
difference refers to total gas energy. The replay used no snapshots.

The separate 100 Mpc/h [l_PP pilot](../peak_pilot_l13_1775518/README.md)
uses QUMOND job 1775560 and Newtonian baryon job 1775642. Both read
the Q branch of MUSIC job 1775518. The Newtonian deck differs only in
use_mond. Both jobs use the binary from 1772596 and the same tracer,
cooling, enrichment, stellar and AGN settings. No snapshots are requested.
The Newtonian deck is at
/gpfs/kjhan/RAR_QUMOND/runs/peak_pilot_l13_1775518_n/effective.nml.

Job 1775653 requires both jobs and this replay to succeed. It compares
the input hashes and actual integration clocks before reporting the
acceleration ratio. The result will describe a whole-box diagnostic
at startup. Measuring a local rotation curve requires spatial fields.
LCDM job 1775559 uses different initial gas fields and live dark matter.
It is excluded from the fixed-baryon gravity ratio.
