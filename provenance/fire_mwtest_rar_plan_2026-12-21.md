# Where does the difference from the radial acceleration relation come from?

Use the [fixed host and ring selection](fire_mwtest_plan_2026-12-21.md).
This extension follows inspection of the eight lower mass hosts and the
first m12i mass checks and two individual force entries. It is exploratory.
Use g_ref = g_bar / [1 − exp(−√(g_bar/g_dagger))] from
[McGaugh, Lelli & Schombert (2016)](https://arxiv.org/pdf/1609.05917)
with g_dagger fixed to 1.2 × 10⁻¹⁰ m s⁻². Use no observed velocities.
The reference is a common ordinate for comparing three fields.
The static QUMOND calculation uses its original interpolation function.

For the six fixed outer rings give every galaxy the same weight. Compare
the mean-square difference in log acceleration for native minus QUMOND,
gas minus native, and each of the three minus the reference. Split
the mean square into the contribution of the galaxy mean residual and
the mean square about that mean. The first term includes any common
offset. Report both terms and the scatter of the means across galaxies.
Also examine the wider 3.25–15.75 kpc interval. Never fill in an
unusable gas velocity. Score complete gas intervals as a subset and
show the force scores on that same subset. Report grid differences.
This calculation does not estimate intrinsic observational scatter.
