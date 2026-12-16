# DDO 52 frozen natural-weighting mock test

All 55 trials in Grammar array 1765014 completed successfully. Job
1765015 checked the individual artifacts, seed assignments, and
pinned plan before scoring both reductions. The 19 calibration
realizations reproduce the [published bands](../ddo52_natural_calibration_1765345/README.md).
The following results use the other 36 noise realizations, excluding
the two development seeds. All four full-ring fits were usable on
every held-out seed.

| Pairwise full-ring comparison | True injection | Correct | Wrong | Both | Neither |
| --- | --- | ---: | ---: | ---: | ---: |
| QUMOND versus NFW | QUMOND | 19 | 0 | 17 | 0 |
| QUMOND versus NFW | NFW | 14 | 0 | 20 | 2 |
| QUMOND versus local vector | QUMOND | 8 | 0 | 28 | 0 |
| QUMOND versus local vector | Local vector | 0 | 1 | 30 | 5 |

In the supplementary four-band comparison QUMOND alone is recovered
in 6/36 QUMOND injections, with 30/36 overlapping calls. The
pointwise exact 95 per cent interval for 6/36 is 6.37–32.81 per cent.
At least one of the three controls is classified as QUMOND alone in
1/36 seeds, with pointwise limits 0.070–14.53 per cent. The sole
false call comes from the smooth control. Count the union once per
shared noise seed. No incomplete controls need to be added. This call
and the single pairwise local-vector error concern different rules.

In the smooth injections the absolute contrast reaches 0.054 dex
for 2/36 fixed-window estimates and 22/36 searches over the six
overlapping radial windows. At the window of the strongest injected
QUMOND feature (18, 63, 108 arcsec), the recovered sign agrees in all
36 trials. Searching for the largest observed absolute contrast
recovers both the location and sign in 10/36. The signed sector
difference supplies only 1/36 correct QUMOND calls against the local
vector control after applying the fit mask. Four are wrong and 31
agree with both bands.

These rates describe the adopted brightness, beam, kinematics and
noise at fixed inputs for this galaxy. The injected primary QUMOND
contrast is itself compatible with multiple models. The highest
single-model recovery rate therefore does not measure unbiased
recovery of that input contrast. The test measures how readily a
pipeline can locate and assign a bend under controlled conditions.
It provides no independent sample of galaxies.

[Full-ring report](full_ring.json) · [Sector report](sectors.json) ·
[Frozen seed plan](plan.json) · [Execution manifest](manifest.json)
