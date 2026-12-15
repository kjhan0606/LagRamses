# Opposite rays in acceleration and projected velocity

Grammar 1752377 finished on grammar050 in 18 s. The [design](../mhongoose_differences/README.md)
uses [48 static force solutions](../mhongoose_odd_1752289/README.md).
The 1,920 rows describe 20 models in two frames for each solution.
All nine DC14 choices pass the stellar-to-dark mass ratio check.
The projection evaluates the analytic DC14 profile at every emitter.
No radial cut restricts the emitters to the fit interval from 0.01
to 1 virial radius. The resulting predictions can include radial
extrapolations. An evaluated case can contain undefined circular
speeds. The binary archive preserves
those values, both filter families, the coverage masks, the covariance
for unit centroid noise, and the smooth rotation control.

The table gives counts of disjoint QUMOND and spherical halo ranges
for independently varied nuisance parameters. Columns 2 to 4 include
both origins and frames. Columns 5 and 6 hold the centre at the infrared
position and keep both frames. Each fraction counts disjoint ranges
among valid triplets. A dash denotes no valid comparison.

| Galaxy | Intrinsic step | Intrinsic bend | Projected step or bend, both centres | Projected step, infrared | Projected bend, infrared |
| --- | --- | --- | --- | --- | --- |
| NGC 7424 | 3/9 | 1/9 | — | 4/9 | 5/9 |
| ESO 300-G014 | 2/7 | 1/7 | — | 3/8 | 6/8 |
| ESO 302-G014 | — | — | — | — | — |

The largest intrinsic endpoint gaps are 3.48e-12 and 4.42e-12 m/s²
at middle radii 168 and 104 arcsec in the first two galaxies. Both
QUMOND ranges fall below the corresponding halo ranges. A uniform
frame acceleration and a centred spherical halo cancel in the intrinsic
contrasts. A circular speed derived from a square root lacks either
cancellation. At the published dynamical origin after frame subtraction,
all eight QUMOND cases lack a valid beam projection for every triplet
in both galaxies. The third galaxy lacks common paired H I support.
No observed velocity enters. No original eligibility decision changes.

See [all triplets](products/envelopes.csv), [counts](products/summary.csv),
and the [mesh transfer](../mhongoose_transfer_1752407/README.md).
The force calculation uses uniform periodic meshes and provides no
test of adaptive mesh boundaries or of the gas response.
