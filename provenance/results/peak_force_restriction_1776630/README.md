# Vector check on the uniform baryon-only parent

Grammar 1776630 read the snapshot from 1774530 at a = 0.020007157295234.
A separate periodic FFT calculation used the snapshot gas density and
the same finite-volume QUMOND prescription. The L2 norm of the difference
between the two acceleration fields divided by the FFT field norm was
1.40e-14 across the full box. The two Poisson residuals were below 1.3e-12.

Within two and four cells of l_PP the calculation removed the mean vector
of each aperture separately. The relative vector differences were
3.52e-13 and 1.69e-13. The corresponding QUMOND to Newtonian RMS ratios
were 6.339 and 6.342 for this same evolved gas density. The Newtonian
field contains no dark matter.

This control has one occupied level. A zero restriction error is expected.
With refinement the average of native forces and the force calculated
from averaged gas can differ even for exact discrete solutions.
The multilevel comparison must report that difference separately from
the consistency of stored parent accelerations with their leaf averages.
