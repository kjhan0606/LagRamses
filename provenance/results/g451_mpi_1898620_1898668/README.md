# MPI scaling before the first stars in G451

The [Grammar records](jobs.psv) and [timings](timing.csv) cover four
coarse updates per job. We exclude the first update from the mean.
The last column uses Slurm's entire elapsed time including startup,
output and verification. The CPU cost ratio covers the same three
updates as the mean. Each combination has one placement.

| Model and starting step | MPI ranks | Seconds per update | Speedup | CPU cost ratio | Whole job speedup |
| --- | --- | --- | ---: | ---: | ---: |
| ΛCDM 572 | 8 → 128 | 212.03 → 22.27 | 9.52 | 1.68 | 3.42 |
| ΛCDM 572 | 32 → 128 | 73.05 → 22.27 | 3.28 | 1.22 | 1.41 |
| QUMOND 621 | 16 → 64 | 449.67 → 121.27 | 3.71 | 1.08 | 3.20 |

## Which measurements support another test?

The [32-rank restart](../g451_l4_32_1897532/) and [128-rank restart](l128/)
used identical executable, input and parent manifest hashes. They
advanced through the same scale factors and ended with the same
number of leaves. The [32-rank comparison](../g451_l4_check_1897595/)
and [128-rank comparison](l/comparison.json) each tested the fields
against an eight-rank reference. The [repeat check](../g451_l8_repeat_1898701/)
compared those references. There was no direct comparison of all
32-rank and 128-rank cell values. At 128 ranks the relative L2 error
in particle velocity against the corresponding eight-rank reference
was 2.39 × 10⁻¹⁰. No star or sink had formed.

The larger job waited 10,824 seconds longer than the 32-rank job.
At the measured saving of 50.78 seconds per update, about 214 updates
would offset that difference before startup and I/O. The jobs were
submitted at different times. This example cannot predict future queue
delays. The tests used HLLC, while the current production runs use LLF.
A new scaling test should compare 32 and 128 ranks from the same LLF
checkpoint, including restart cost and the final state, before changing
the production layout.

For QUMOND the [16-to-64 comparison](../g451_q4_check_1897349/) has
a spatial check. The earlier [128-rank attempt](q/accounting.psv)
started at step 480. Its MPI step completed but the batch failed.
[Job 1898668](q/diagnosis.json) recorded nine failed inventory checks
over four updates. The discrepancies involved net momentum, and
the evolved mesh was unavailable for a field comparison. We exclude
that run from the timing table. The separate [solver test](../g451_q29_remap_1924418/)
uses 64 ranks throughout.

Run `python3 -IsB timing.py | cmp - timing.csv` and
`sha256sum --strict -c bundle.sha256` to verify the compact records.
The source directories on Grammar were g451_l128_1898620 and
g451_q128_1898668 under /gpfs/kjhan/RAR_QUMOND/analysis. Their input,
parent and output manifests all passed verification.
