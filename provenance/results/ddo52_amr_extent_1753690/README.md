# DDO 52 disc coverage at matched 0.5 kpc spacing

Grammar 1753690 used the [two DDO 52 mass maps](../ddo52_disc_map_20261203/README.md) without opening observed velocities. Each cell integrates both exponential vertical profiles. The 64 kpc periodic box has an L3 base with L7 cells in a central rectangular region. R is the half-width along each in-plane axis, and Z the vertical half-width. Every sample uses the same 0.5 kpc spacing on both sides of the midplane. The coarser cells outside this region are face-balanced. This is a static sparse reconstruction of the composite operator, with no hydro evolution or new lagRamses run.

The bend in dex is the median inward acceleration at 72 arcsec after taking its logarithm and subtracting the straight line between 36 and 108 arcsec in log radius and log acceleration. Each ring uses 128 azimuths. The matched FFT uses the exact same piecewise constant AMR density, extended to 128³. The full FFT retains the original map integrated directly onto 128³. All fields use second-order forces here. The first and second entries of each array in extent.json are Newtonian baryons and total QUMOND respectively.

| R, Z (kpc) | Leaves | Natural AMR | Natural matched FFT | Robust AMR | Robust matched FFT |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6, 1 | 4040 | −0.035284 | −0.039500 | −0.024172 | −0.027471 |
| 8, 1 | 6168 | −0.034919 | −0.037895 | −0.024272 | −0.026241 |
| 6, 2 | 6840 | −0.037729 | −0.039532 | −0.025855 | −0.027507 |
| 8, 2 | 10928 | −0.037045 | −0.037930 | −0.025533 | −0.026278 |

For the natural and robust maps the full FFT gives −0.037926 and −0.026287 dex. At R = 8 kpc, doubling Z reduced the absolute AMR to matched FFT gap from 0.00298 to 0.00089 dex and from 0.00197 to 0.00075 dex. At R = 6 kpc and Z = 2 kpc the apparent agreement with the full FFT partly reflects cancellation of mesh and source effects. At R = 8 kpc and Z = 2 kpc both matched FFT values lie within 0.00001 dex of their full FFT values.

The map difference of about 0.01164 dex in the full FFT exceeds the residual mesh differences here. The two maps are reductions of one galaxy. No independent detection or cosmological preference follows. The vertical scale heights are smaller than the finest cell width. A finer matched-spacing test is needed before adopting a coverage prescription.
