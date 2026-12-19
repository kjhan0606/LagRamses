# Zero-metallicity stars before any mass return

Grammar 1791671 ran a fresh one-rank QUMOND box at z = 49. Its
initial gas had X = 0.76, Y = 0.24 and zero metals. The initial
mesh reached L5. Both source widths were 1/32 of the box, one L5
cell or four L7 cells. The [enriched box](../peak_pop_restart_1791645/)
used a different source width and rank count.

An earlier submission (1791662) stopped before launch because
the audit marker was missing. The next (1791664) rejected a width
of 1/64 on the initial serial mesh before evolution. The final
run used the resolved width and passed both checks.

All 69 stars formed at L7 with zero birth metallicity. The ledger
recorded 5,255 Population III intervals. None returned positive mass.
The summed energy release and final gas metal mass were zero.
The oldest sampled age was 2.3191 Myr. The maximum absolute drift
in gas plus stellar mass was 7.99e-15 in box units. The largest
absolute residual in the two monitored field entries was 9.89e-10.

This verifies the selection of the primordial prescription. To test
ejecta one must follow stars to a positive return and check the gas
and stellar budgets. The existing guards on restart and on the
distributed composite QUMOND path remain in place.
