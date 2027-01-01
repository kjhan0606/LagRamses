# The first new mesh level in the G451 ΛCDM restart

The [ΛCDM log](report.json) first shows level 13 at step 840
(redshift 46.01438) in Grammar job 1913267. The preceding mesh
at step 839 reached level 12. QUMOND job 1910324 still reached
only level 12 in both records surrounding that expansion factor
and through redshift 39. These are whole-box counts in the original
zooms with initial level 12. We have yet to locate the new cells
relative to G451. They may lie outside the target.

| Model | Step | Redshift | Finest level | Leaves on finest level | Stars | Sinks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| QUMOND | 666 | 46.02482 | 12 | 30,997,304 | 0 | 0 |
| ΛCDM | 840 | 46.01438 | 13 | 216 | 0 | 0 |
| QUMOND | 667 | 45.96017 | 12 | 30,994,784 | 0 | 0 |

Both runs use LLF. Their refinement criteria, species, initial fields
and expansion histories differ. We cannot attribute this difference
to the force law alone. Both require level 20 for stellar birth.
The [earlier report](../g451_early_refinement_1910324/) used the rejected
ΛCDM HLLC run. Its step 839 onset belongs to that integration only.

## Cooling through the mesh change

The [check](compare.py) uses the mesh at the beginning of each
update and the scale factor at the end. Each oct contributes eight
cells. Each oct on the next level replaces one leaf. For all 388
level records in 76 updates (labels 772–847), the cooling count
matched this calculation at each level. The sum also agreed with
the gas inventory. Every level used the same proper interval as
its parent within each update, including the first call on level 13.
This tests synchronization for this deck with no subcycling.

All 216 level-13 cells initially had a positive thermal source.
At label 847 the level had 288 cells, of which 277 had positive
and 11 negative sources. The integrated change was positive in
each of the eight updates on this level. The largest discrepancy
between the committed change and heating minus cooling was
2.63e-10 or less in units of heating plus cooling. This measures
the [cooling operator](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/cuRamses/cooling_fine.kjhan.f90#L611-L627)
before subsequent corrections. It cannot establish a gas temperature
trend or the energy balance of the galaxy.

The [separate Slurm sample](status_034452.json) confirms step 848 at
03:44:52 KST on 2 January 2027. The [tests](tests.txt) replay the
recorded log prefixes, including the first growth from 216 to 288
cells. They reject a missing level, a shifted clock, inconsistent
source counts and opposite leaf-count errors that cancel globally.
No snapshots were written or read. The live prefixes cannot certify
the final output.

Run from this directory on Grammar with one thread.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c bundle.sha256
/home/kjhan/miniconda3/bin/python -IsB verify.py -v
```
