# Local consistency of zoom accelerations

Grammar job 1777486 tested the centred curl on a quadratic potential
and on rigid rotation. A missing cell and the outer faces test the
stencil mask. Both the whole sample and a half-space selection recovered
zero and √2 respectively for the ratio below.

For each L14 leaf with six L14 leaf neighbours, J is the Jacobian of the
stored acceleration, estimated with centred differences. We report
the root sum of squares of curl divided by the root sum of squares of
the Frobenius norm of J. Both factors use the same cells. The other
two RMS values include one factor of cell width and use code units.
A uniform acceleration drops out.

The lattice distance to the nearest missing or refined cell is 1 for
an excluded leaf, 2 for the edge sample, 3–5 for the near sample and
at least 6 for the core. Tagged samples use the local tracer fraction
above one half. These are spatial selections before star formation cuts.
L15 substructure can also create holes in the ΛCDM sample. Neither the
sample sizes nor the physical locations need coincide between models.

With uniform neighbours the least-squares gradient in composite_slopes
reduces to a centred difference. A second centred derivative commutes
in a complete interior stencil. The edge statistic also uses gradients
reconstructed next to a level change. It can therefore differ from zero
even for an exact solution on the composite mesh. A small interior curl
alone cannot bound errors in the magnitude of gravity or verify the
source equation. The test omits the immediate interface cells.

Jobs 1777487 and 1777488 request this diagnostic at a = 0.01007596192292711
after checks on the QUMOND and ΛCDM snapshots from 1776625 and 1776871.
