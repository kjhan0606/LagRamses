# Shared FFT setup in the QUMOND field solve

Grammar 1917489 compared separate setup and shared setup for the
Newtonian and QUMOND field solves on a frozen mesh with 290,816
leaves. The runs used the same linear operator, right-hand side
construction, relative residual limit, and Chebyshev smoother.
The test repeated both orders on one rank and on four ranks with
the dense and sparse MPI routes.

In every case the number of FFT setups fell from two to one.
The Newtonian field and phantom density matched exactly. The
maximum differences in QUMOND potential and force, relative to
the peak magnitude of the corresponding field component, were
(7.32\times10^{-16}) and (1.68\times10^{-14}). Both solves
needed six iterations in each test, with residuals below
(10^{-9}). In the two dense MPI comparisons, the measured
solver and field-check times fell from 0.728 seconds to 0.720 and
0.722 seconds. The sparse tests had mixed timing. These timings
cover the frozen mesh.

The first attempt, 1917462, stopped at a bitwise comparison of the
QUMOND potential and forces. The [reanalysis](reanalysis.json)
checked all saved AMR cells, the unchanged Newtonian and phantom
fields, and the independent residual limits. The corrected
verification reproduced the results. The job wrote no simulation
snapshots. Both runs removed their temporary fixture arrays after
the comparisons were evaluated. The [earlier cleanup ledger](temporary_cleanup.tsv)
lists the 41 files that occupied 467,894,272 bytes.
