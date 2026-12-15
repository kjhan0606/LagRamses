# Resolution transfer of fixed velocity scores

Grammar 1752407 finished on grammar034 in 7 s. The fit uses
[beam predictions](../mhongoose_projection_1752377/README.md) on the
250 pc mesh. Replay keeps the same weights, support, and midpoint on
the 125 pc mesh. The [full table](products/transfer.csv) covers 243
potential comparisons. Of 93 positive coarse gaps, 87 retain separation,
five lose required samples, and one loses separation. Another 147 lack
common triplets and three have no positive gap. The comparisons share
inputs and cannot count as independent statistical trials.

No galaxy supplies a score covering both origins and both frames.
For the infrared origin and both frames the combined step and bend
score gives the following limits in km/s. Each limit is the smaller
of the 250 pc half gap and the signed clearance on the 125 pc mesh.
A smaller absolute error at every individual centroid suffices to
preserve the decision for the finite set of model predictions.

| Galaxy | Triplets | Rank | Nominal NFW | 18 haloes | Haloes, local RAR, and smooth rotation |
| --- | --- | --- | --- | --- | --- |
| NGC 7424 | 9 | 11 | 0.3586 | 0.3190 | 0.0861 |
| ESO 300-G014 | 8 | 10 | 0.3857 | 0.3417 | 0.0335 |
| ESO 302-G014 | 0 | 0 | — | — | — |

Each control family has a separate coarse fit. The broadest control
uses 8 QUMOND cases, 144 halo cases, 8 empirical cases, and 4 smooth
rotation controls per galaxy and mesh, including repeated controls.
The conservative limits assume the adopted rotation sense. The
limits measure deterministic sensitivity, without any observed
velocity residual or measured significance. Numerical transfer over
two meshes on the same images cannot establish convergence or
independent validation. The original matched-acceleration test
remains failed. See [frozen weights](products/weights.json).
