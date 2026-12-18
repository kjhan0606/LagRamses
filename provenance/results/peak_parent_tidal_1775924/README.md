# Independent periodic acceleration check at z = 99

Grammar 1775924 computes the uniform 256³ Newtonian field, takes
the discrete divergence of the MOND excess flux on faces, then solves
the second periodic Poisson equation. It uses the same baryon-only
density file as the two initial publications in initial_publications.txt.
Both direct finite-difference residuals are below 1.4e-12.

| Volume RMS in code units | Independent FFT | lagRamses | Relative discrepancy |
| --- | ---: | ---: | ---: |
| Newtonian | 6.7921885040e-8 | 6.7921885170e-8 | 1.91e-9 |
| QUMOND | 6.2294447620e-7 | 6.2294445714e-7 | 3.06e-8 |

Job 1775916 used 3.0856776e24 cm/Mpc and nominal cosmological values.
It gave 6.2348543383e-7 for QUMOND, about 0.087% higher. The executable
for 1774530 contains 3.08e24 in the units routine, consistent with
patch/cuRamses/units.f90. Job 1775924 uses that conversion and the
GRAFIC header values. The comparison tests global amplitudes only.

The global RMS ratio is 9.1715. In each spherical sample we subtract
the vector mean separately for each model after solving both fields.
The relative RMS ratio spans 6.61 to 11.39 at radius two parent cells.
At l_PP it is 8.076 and 8.077 at two and four cells. Alignment is the
cosine between the two concatenated mean-subtracted vector fields.
The six selected positions share one realization. This spatial variation
does not establish a population trend. These are initial gas forces on
a uniform grid, before nonlinear galaxy formation. The Newtonian field
has no dark halo. A zoom comparison requires spatially matched fields
and a check of refinement boundaries.
