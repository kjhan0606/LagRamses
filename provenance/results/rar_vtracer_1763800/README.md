# Independent tracer weights in the NGC 2403 annuli

Grammar job 1763800 reuses the selected annuli and all disc parameters
from [the isolated force calculation](../rar_vwindow_1762117/README.md).
The force observable is the tracer-weighted restoring acceleration
divided by the tracer-weighted height in each annulus. The tracer weights
are exponentials in radius and positive height with scale lengths of
1, 2 and 4 kpc radially and 0.15, 0.30, 0.60 and 1.20 kpc vertically.
We apply the same weight to the QUMOND field and Newtonian baryonic
subtraction within an annulus and allow both annuli to choose different
weights. The 144 pairs of weights each use 2400 disc combinations.

For an arbitrary positive weight confined to the same annuli, the
pointwise ordering still holds at every paired position if

    q0² ≥ [(zQ + w/2)² − (zP − w/2)²] / [(RP − w/2)² − (RQ + w/2)²].

The comparison requires the same azimuthal weight in both integrals
after weighting by height. The bound is sufficient for the complete
annular supports and gives q0 ≥ 0.776951 for the chosen apertures.
The quantile pairing under uniform volume weights gives q0 ≥ 0.681633.

The uniform calculation reproduces the archived force fraction and
fractional tolerance. Among the exponential weight pairs, the
minimum outer excess fraction from components below q0 is about 13.94
per cent. The smallest fractional tolerance on both total restoring
forces is about 2.07 per cent. Halving the angular cutoff and quadrature
size changes the latter by 0.00022 percentage points. Flaring, warps,
beam smearing and dynamical errors in estimating the restoring force
remain outside the calculation. Tracer weights and positions are
prescribed, and no measured velocities or vertical forces enter.

The [HALOGAS DR1 cube headers](https://doi.org/10.5281/zenodo.2552349)
give beam axes of 21.07 by 13.50 arcsec in NGC 4244 and 19.10 by
13.42 arcsec in NGC 5023. Using the adopted distances of 4.4 and
6.6 Mpc, the beam axes are 0.45 by 0.29 kpc and 0.61 by 0.43 kpc.
These scales test the feasibility of resolving 0.50 kpc windows.
Both targets match previously screened positions in the
[HALOGAS geometry audit](../halogas_1762090/README.md). The cubes
were probed only through header byte ranges. No target was admitted
as an independent confirmation by the beam check.
See the distance assumptions for
[NGC 4244](https://doi.org/10.1088/0004-637X/740/1/35) and
[NGC 5023](https://doi.org/10.1093/mnras/stt1153).
