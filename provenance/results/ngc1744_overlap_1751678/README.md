# A shared convex average for the resolved NGC 1744 predictions

Grammar 1751678 completed on grammar045 in 2 s at
9050d41addd3d7dcdb5f7cb249db78fb4299b72f. The [calculation](../../tools/ngc1744_overlap.py)
read the [sky predictions](../ngc1744_sky_1751511/products/los_margin.json)
and six beam tables from Grammar 1751511. All inputs passed the original
hash checks. Run `sha256sum -c artifacts.sha256` for the saved result.

For each model keep the three resolved contrasts centred at 6.13,
6.85, and 7.57 kpc in order. The [empirical entry](overlap.json)
gives nonnegative rational weights summing to unity within each model.
Three QUMOND vectors and two empirical RAR vectors have the same
weighted average, approximately (−0.742951, 1.864135, −0.755670) km s⁻¹.
The solver used floating point only to select columns. Rational
elimination and a separate replay of the stored weights verified
equality for the original decimal table entries.

A linear functional strictly above a common threshold on every QUMOND
vector would also exceed the threshold on the average. A functional
strictly below the threshold on every empirical vector would give the
opposite result on the same average. Strict linear separation therefore
fails for the selected contrasts. The averages supply a mathematical
test and need not correspond to individual mass maps. The result does
not imply equality of any two individual predictions. The direct
positive gap in the nominal NFW test supplies separate evidence for
separation from NFW. Failure to find an overlap alone would not suffice.
