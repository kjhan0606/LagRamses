# How tightly must the stellar mass be constrained?

Grammar 1755522 at 51beec1 enumerated all pairs of eligible windows in the nearby nonpilot subset. Without angular cuts the nominal and independent counts reproduce the [tree search](../sparc_cross_pairs_1755516/README.md) at each tolerance. For each pair we bisected the largest half-width h ≤ 0.2 such that both disc M/L values can vary independently within [0.5−h,0.5+h]. All three baryon accelerations must match and the middle signed gas fractions must differ by at least 0.50 throughout. The bulge M/L stays at 0.7.

For nonzero angular thresholds we applied each cut to the smallest projected minor-axis gap before ranking. We also imposed 30 arcsec on UGC 00731 and UGC 07524 and 10 arcsec on KK98-251 from the [partial beam inventory](../sparc_beam_inputs/README.md). These cuts leave other beams unverified. In particular [UGCA 442](../ugca442_kinematics_20261203/README.md) has a 40 arcsec beam and its two leading 15 arcsec entries should be dropped. All angular figures assume a flat disc.

At 0.10 dex, 15 arcsec and h ≥ 0.05 the other pairs are DDO 168 with NGC 300 (h ≈ 0.0691), and ESO 444-G084 with NGC 300 (h ≈ 0.0508). Neither is independent of the earlier population fit. The second has an [inclination discrepancy](../eso444_kinematics_crosscheck_20261203/README.md). These are conditions on the input calibration, not measured uncertainties. Both pairs share a galaxy. A 20 arcsec cut leaves no h ≥ 0.05 case at 0.10 dex.

[Counts](products/counts.csv) · [Per-pair optima](products/rank.csv)
