# Group 480 pressure replacement over the first twelve coarse intervals

Grammar 1763460 at 87fcb4fe matched all 75 step and level combinations from [the instrumented run](../g480_pfix_run_1763411/README.md) to the [original thermal ledger](../g480_twelve_1763185/zoom/ledger.csv). The [table](steps.csv) uses zero-based step indices. The fraction of leaf updates with an energy replacement rose from 0.0249 percent in interval 0 to 39.19 percent in interval 11. The integrated energy added in interval 2 first exceeded the gross thermal work over that interval, at 1.215 times the heating plus cooling magnitudes. At interval 3 the ratio was 2.797.

In the last four intervals the added energy was nearly flat at 2.036–2.043 × 10⁵⁷ erg per interval while the gross ratio rose from 16.24 to 23.91. The durations differ. The increasing ratio therefore cannot by itself demonstrate an increasing numerical heating rate. The correction divided by summed absolute pre-correction internal energy peaked earlier at 16.75 percent in interval 7 and fell to 11.84 percent in interval 11. In the last interval L11 alone reached 47.49 times gross thermal work but only 2.87 percent of its repeated absolute internal energy sum.

The paired runs 1763541 and 1763568 use the first four intervals, which capture the first crossing of unity. Both effective namelists matched their preflight records. Direct comparison of corrected temperatures or entropy and the force on the galaxy will require additional evidence. These are early gas updates before stars form.

Verify with `sha256sum -c artifacts.sha256`.
