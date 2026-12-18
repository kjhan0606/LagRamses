# Long-mode reversal from z=99 to z=48.98

Jobs 1776096 and 1776097 evolved the same altered baryon density and
velocity fields in the 100 Mpc/h periodic cube. Both used 621 steps
of 0.0425 and 256³ cells. Their namelists differ only in use_mond.
Both omit CDM. No stars or sinks formed. The rank logs and one HDF5
dump per run remain on Grammar. Input and output manifests passed.
The two energy checks 1776100 and 1776101 and the motion check
1776604 use these same endpoints.

The two original runs were 1774530 and 1774584. We compare the complex
Fourier coefficients of the change in gas density contrast between the
two epochs, at fixed comoving positions. The long input modes above
25 Mpc/h in wavelength change sign. The short inputs agree up to file
rounding. Each row gives the correlation of growth between the original
and altered box, then the QUMOND prediction score for their difference.

| Integer Fourier radius | Newtonian gas | QUMOND | Difference score |
|---|---:|---:|---:|
| [4,8) | 0.99994 | −0.82044 | 0.99080 |
| [8,16) | 0.77238 | −0.94353 | 0.97439 |
| [16,32) | 0.37781 | −0.84215 | 0.92107 |
| [32,64) | 0.09034 | −0.49916 | 0.77071 |

The score is one minus the residual power divided by the power of the
growth difference. For each Fourier shell we fit a real coefficient
to the original run using the initial acceleration convergence. We
exclude the predicted mode and its conjugate. The predictor and the
forecast RMS are archived in 1776122. The modes share the same box.
The numbers are not independent detection significances. The weaker
Newtonian signal at high frequencies can include grid and hydro errors.
See 1777111 for the long-only force tests in sixteen initial fields.
The evolved result uses one pair and does not establish a galaxy RAR.
