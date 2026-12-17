# Fixed-parent old-state gravity-work replay

Grammar jobs 1769237 and 1769238 completed with exit code zero. The replay
used the verified step 810 checkpoint and evolved 40 steps, across the
original negative-energy failure at step 836. All 640 rank-by-step receipts
were present. Neither the raw flux nor the split update produced any
nonpositive internal energy in this trajectory; the minimum after the split
was 1.38354e-11 code energy units. The largest relative gas mass change
was 9.99e-15. The stellar roster remained empty and no new output or backup
was written. Both artifact manifests were verified.

This validates the particular uniform, first-order LLF, source-enabled replay
with no stars or sinks and no pressure rescue. It does not establish positivity
or accuracy for the adaptive high-order cosmological zoom. The split source
update still requires a consistent AMR/reflux and reconstruction treatment
before that use.
