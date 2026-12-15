# DDO 133 conditional recovery with an option to withhold a label

Grammar 1754654 used c8c23bb and the [P3](../ddo133_shellnoise_1754630/) and [Iorio](../ddo133_shellcenter_1754644/) injections at 60 Myr. No galaxy velocity measurements enter. We checked all forced-choice counts against the parent scores when the candidate ages include 60 Myr.

We minimize the Euclidean third-harmonic residual separately for each gravity family over its available centres and ages. For each held-out noise corner we set a separate acceptance radius for each family. At each candidate centre this is the 104th smallest distance to the generating family among 108 placements in the other three corners. We take the larger radius when both centres are candidates. This empirical rule can favour a family with a broader radius. Placements overlap and the two reductions share visibilities. No formal coverage or independent trial count follows.

Removing 60 Myr from the candidate library excludes it from the minimization in both calibration and testing. Calibration still uses injections generated at 60 Myr. This tests missing templates at that age and does not demonstrate generalization to an unknown age. The only generating halo is the nonnegative spherical fit to the mean QUMOND field.

## Both centres available, 60 Myr omitted

Ranges below span the two injection centres and two reductions. Each row of the underlying table has 144 placements. Correct and wrong count only unique decisions. Both and neither lead to no decision.

| Third harmonic | Injected model | Correct | Wrong | Both | Neither |
|---|---|---:|---:|---:|---:|
| Full | QUMOND | 137–144 | 0 | 0 | 0–7 |
| Full | Spherical | 43–118 | 1 | 19–95 | 4–6 |
| Detrended | QUMOND | 44–135 | 0 | 1–98 | 1–8 |
| Detrended | Spherical | 0 | 1–6 | 138–143 | 0 |

The [figure](products/decisions.pdf) shows the detrended comparison. The lower four bars omit 60 Myr from the library. The upper four include it. A constant and a log-radius slope are removed in each quadrature. The full harmonic retains broad structure. Recovery is strongly asymmetric after detrending. With natural weighting, P3 spherical injections and only Iorio candidates including 60 Myr, 62 of 144 placements uniquely select QUMOND and only 3 uniquely select the spherical family. With both centres available these numbers become 6 and 6, with 132 ambiguous placements. Withholding a label cannot compensate for a missing centre.

These are tests of a limited synthetic library with a common brightness map, prescribed forcing and a single injection age. An independent test needs other histories and non-spherical alternatives before using the full harmonic as a gravity discriminator.

[All outcomes](products/scores.csv) · [Acceptance radii by fold](products/limits.csv)
