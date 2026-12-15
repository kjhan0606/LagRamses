# DDO 133 signed radial bends across gravity grids

Grammar 1755580, 7543573. The same P3 extended-light, M/L 0.3, robust
H I map at PA 20 degrees was represented on three [gravity grids](../ddo133_gravity_check_1754150/README.md).
Each published halo choice from [the radial comparison](../ddo133_maprar_1754558/README.md)
at view zero was held fixed. All 24 tests (four assignments, three grids,
two angular samplings) locate the largest absolute broad bend difference
at 66, 99 and 143 arcsec with negative QUMOND minus halo sign. Each bend
is the middle log10 acceleration above the interpolant in log radius.

| Pitch | NFW force choice | DC14 force choice | Minimum peak speed error, declining shells |
|---|---:|---:|---:|
| 125 pc | −0.05185 dex | −0.05526 dex | 0.353 km/s |
| 62.5 pc | −0.05508 dex | −0.05819 dex | 0.415 km/s |
| 31.25 pc | −0.05551 dex | −0.05859 dex | 0.425 km/s |

The table uses 1024 angles. The final column allows any nonnegative,
nonincreasing spherical density and minimizes the largest absolute
speed error over ten radii. It does not require identical bends.

For exact matching the 20 by 10 chord operator has rank eight. Its
null space is spanned by a constant and log radius. Thus the alternative
total acceleration must equal s times the QUMOND acceleration times
10^(u t), with u the log radius scaled from zero to one and s positive.
Shell density differences and the final shell density must be nonnegative.
For each tilt bin we relaxed each linear inequality in s independently
by maximizing its coefficient term by term. The bins cover −2 to 2 in
steps of 1e−5. Outside this range one endpoint differs by over one dex.
The numerical lower bound is capped at one dex. All six calculations
exclude exact equality with maximum acceleration discrepancy below that
cap. A blank upper endpoint indicates no witness within the cap. This
does not constrain the cost of approximate equality at finite precision.

These are correlated model tests on one source. There are no measured
velocities, beam propagation, pressure corrections or cosmological halo
priors in this calculation. Nonnegative shells without the declining
density condition were already found to match the reference map.

[Fixed choices](products/frozen.csv) · [Bounds](products/cost.csv) · [Forces](products/profiles.csv)
