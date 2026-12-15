# Minimum radius of a fixed NFW exterior in DDO 133

Grammar 1755784 used 31493d6. The [fixed join grid](../ddo133_anchor_1755767/README.md)
minimized the maximum absolute speed difference. Its exhibited solution
could miss one ring's error bound when another admissible solution
would satisfy all ten. Here we impose every [marginal speed error](../ddo133_shellpower_1755737/products/errors.csv)
directly on the difference from QUMOND, using the same 432 assignments
and no observed speeds.

At a trial join radius a, all rings at or beyond a must agree within
their errors using the assigned NFW profile. Interior rings use
the shifted concave envelope with the enclosed mass fixed at a and
density bounded below by the exterior density there. Moving a outwards
can only enlarge the family because the intervening NFW segment is
itself declining. We bisect on a from zero to R200c. Zero indicates
the unmodified NFW profile suffices. The checks at ±0.0001 kpc from
the bracket use direct exterior comparisons and a separate linear
program in interior shell densities where applicable. The full-error
results must also respect all earlier sufficient and exclusion bounds.

## Results

The medians are over 216 assignments per centre. The last two columns
combine both centres. R200c is the critical-density radius in the
parent convention. Each tolerance scales all ten marginal errors.

| Error multiplier | Median a Iorio (kpc) | Median a P3 (kpc) | Largest a/R200c | a beyond last ring | a ≤ 0.1 R200c |
|---|---:|---:|---:|---:|---:|
| 1 | 2.458 | 2.433 | 0.08342 | 174 | 432 |
| 0.5 | 3.311 | 3.179 | 0.09522 | 289 | 432 |
| 0.25 | 3.750 | 3.653 | 0.10086 | 366 | 430 |

At the published error scale only two unmodified NFW assignments
suffice. Both use P3, PA 0, truncated light and M/L 0.7. All 432
permit an exterior starting by 0.084 R200c. At 0.055 and 0.075 R200c
the exact counts are 309 and 422, improving the previous sufficient
counts of 230 and 375. At quarter errors only two need more than
0.1 R200c, both using Iorio, robust H I, truncated light, M/L 0.3,
stellar offset +0.15 dex and concentration offset −0.11 dex.

The join radius measures how far the allowed mass redistribution
must extend under this model. It is not a measured core radius.
The construction permits density jumps and imposes no phase-space,
feedback energy or abundance constraint. Ringwise tolerances have no
joint coverage interpretation. No independent galaxy count, model
odds or cosmological occurrence rate follows from this grid.

[Join brackets](products/joins.csv) · [Speeds](products/witness.csv) · [Counts](products_summary.txt)
