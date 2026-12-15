# Common acceleration at fixed stellar mass in NGC 7424

The [angular bound](../mhongoose_vectors_1752239/README.md) allowed
a 0.05 dex match for one triplet on the 250 pc mesh. The reported
feasible point was on the numerical boundary. The present calculation
minimizes the discrepancy directly and uses the original 11 opposite
pairs at every radius, a single two-component vector for both radio maps,
and positive accelerations on each side. All nine triplets enter at
each mesh spacing and at stellar M/L values of 0.5 and 0.7.

For fixed mass the ratio constraint has the form |n·A − C| ≤ kH.
Here n is the unit vector along the first ray, H is half the sum of
inward forces, and C is half the second force minus half the first.
We minimize k by linear programming and recover the tolerance in dex
as 2 arctanh(k) / ln(10). The program checks primal and dual feasibility,
agreement of the objectives within 1e-9 in k, and all reconstructed
physical ratios. The program also recovers an analytic synthetic case.

Grammar 1752250 completed in 5 s on grammar037 with peak step memory
of 117056 KiB. The [36 solutions](products/fixed.csv) give the smallest
discrepancy at a middle radius of 40 arcsec in all four cases.

| Mesh spacing | M/L 0.5 | M/L 0.7 |
| --- | ---: | ---: |
| 250 pc | 0.04863 dex | 0.04834 dex |
| 125 pc | 0.08839 dex | 0.08651 dex |

The innermost radius of 8 arcsec corresponds to 306 pc. The two
H I beam major axes are 7.69 and 26.02 arcsec. A 0.05 dex crossing
on the coarse force grid fails on the finer grid. The adjustable
frame is a sensitivity test. The original source selection remains
unchanged. No measured velocity was used. The calculation establishes
no physical acceleration of the galaxy or preference for a gravity law.
