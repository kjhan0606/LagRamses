# First LCDM step with the calibrated l_PP initial conditions

Grammar 1781289 reached a = 0.01000222816632185. The initial mesh contained
49,970,817 leaves, with one CDM particle per initial leaf. No L15 grids
were reported. The normalized gas and CDM masses were 0.15651333 and
0.84348667. The comparison with QUMOND must use common physical volumes
because the leaf populations differ.

[Grammar 1781301](../peak_ledger_summary_1781301/) checked the six internal
energy records per rank and level, plus the number of cooling updates.
All minima were positive. The maximum scaled mismatch of the 18 transported
components was 1.36141e-15 over 1,039,680 subfaces, including 9,044 between
ranks. The limiter made no changes. Stars and sinks did not form.

The two finest-level solves reported errors of 5.693e-5 and 1.133e-4.
The latter exceeded the relative tolerance of 1e-4. The CPU routine
also accepts a squared residual below 1e-20 times squared total density.
The run log does not print that absolute quantity. Additional cycles in
a separate diagnostic change the first potential before the second solve,
so the second diagnostic state may differ from this one. Treat the two
as a sensitivity comparison. Neither establishes spatial convergence.
