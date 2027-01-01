# Where does G451 refine beyond the initial grid?

The [first ΛCDM mesh at level 13](../g451_llf_refinement_1913267/)
could lie anywhere in the box. The tracer also covers a buffer
outside the [2,015 original cells](../g451_region_history_1860287/).
The [analysis](../../tools/g451_fine_region.py) measures gas on
levels 13–20 at redshift 39 in three disjoint regions. They comprise
the 175 cells common to five inner selections, the 1,840 remaining
cells of the original selection and the rest of the box. Within
each region we also count leaves with tracer fraction above one half.

The two kinds of fractions have different denominators. We measure
the fraction of each fixed volume that the fine mesh covers. We also
measure the share of all fine gas mass in each selection. When no
fine cells exist, volume coverage is zero and the mass share is
undefined. We check that each child oct maps back to a flagged
parent. Summing the volumes of its finest descendants must recover
the volume of the refined level-12 cell. The result describes the
saved epoch. It cannot locate the first refinement at an earlier step
or identify the physical trigger.

Grammar [job 1923024](submission.txt) waits for ΛCDM writer 1913267.
It also requires the verified QUMOND output from 1910324. The
[script](../../tools/g451_fine_region.sbatch) checks both checkpoint
digests and writes no snapshots or backups. The [tests](tests.log)
use synthetic octs and fixtures. Production results require
`G451_FINE_REGION_VERIFIED` in `COMPLETE` and verified manifests in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_fine_region_1923024`.
