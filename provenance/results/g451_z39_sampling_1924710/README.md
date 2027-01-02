# G451 baryonic mass sampling at redshift 39

[Grammar job 1924710](job.txt) reads the [two original snapshots](../g451_pair_update_1923299/snapshots.txt)
from jobs 1913267 and 1910324. The [script](job.sbatch) runs one
process per model and requests two CPUs and 12 GiB in total for up to
20 minutes. It produces no simulation dumps. The spooled script matched
revision `30e4d51f2`. The [scheduler](scheduler.json) listed the job as
pending for priority at 11:24 KST on 2 January 2027. The results directory
will be `/gpfs/kjhan/RAR_QUMOND/analysis/g451_resolution_1924710`.

[The existing gas census](../g451_apertures39_1923633/measured/) ends at
8 proper kpc. The new measurement extends it to 12, 16 and 20.87 kpc.
Check the 24 original gas apertures and all 18 independent ΛCDM counts
before interpreting the outer shells. The two density peaks define
locations in both snapshots. The same location need not correspond to
the same gas or even to a common gravitationally bound object.

The [analysis](../../tools/g451_resolution.py) sums the current masses
and squared masses of gas cells and stars separately. Each sphere
includes centres on its outer surface. The first shell covers the
innermost sphere and later shells exclude their inner boundary. We
compute the effective count as the square of the mass sum divided by
the sum of squared masses. It equals the number of positive masses
when those masses are equal and falls as a few objects dominate.
An empty sample has no effective count. This statistic measures mass
sampling. Angular coverage, gas motion and the million-particle halo
criterion require independent tests.

When a stellar association is available, the analysis uses the selected
stellar centre and the radii of its RAR profile. The [isolated tests](staged-tests.txt)
check shell boundaries, the periodic seam, unequal masses, zero-mass
stars and the assignment of each model to a worker. The existing
controllers continue to use their pinned revisions.

## Results

[Job 1924710](measured/accounting.psv) finished in 99 seconds.
The [cross-check](measured/verify.py) matches all 24 enclosed gas
masses and cell counts through 8 proper kpc. Both fine and coarse CDM
counts agree with the independent census in all 18 apertures. The two
[original outputs](measured/snapshots.txt) contain no stellar particles.

The [shell counts](measured/resolution.json) show why the choice of
centre matters. The table lists raw counts and effective counts rounded
to the nearest cell between 12 and 16 proper kpc.

| Centre | Model | Gas cells | Effective count |
| --- | --- | ---: | ---: |
| ΛCDM peak | ΛCDM | 858,081 | 832,452 |
| ΛCDM peak | QUMOND | 858,081 | 858,081 |
| QUMOND peak | ΛCDM | 689,324 | 169,108 |
| QUMOND peak | QUMOND | 560,306 | 12,559 |

The ΛCDM sphere around the QUMOND peak also includes 4,801 coarse CDM
particles within 12 kpc and 22,470 within 16 kpc. At the ΛCDM peak the
sphere remains free of coarse CDM particles through 20.87 kpc. A force
comparison at the QUMOND peak beyond 8 kpc requires a separate check
of resolution effects. These gas counts cannot establish whether a
galaxy meets the particle threshold. Run
`python3 -IsB measured/verify.py` to reproduce the table checks.
The [next measurement](../g451_z29_sampling_1926673/) repeats the same
selection at redshift 29.
