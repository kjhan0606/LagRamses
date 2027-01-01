# G451 restart settings for the original pair

The original QUMOND run allocates 65,536 particles per rank. Both
models allow eight live black holes. These storage limits can interrupt
a later restart as the stellar population grows. The proposed change
starts at the restart from redshift 29 to 24 and keeps the same rank
layout. It leaves the black hole formation and accretion criteria intact.

| Allocation per rank | Lambda CDM | QUMOND |
| --- | ---: | ---: |
| Particle slots | 8,000,000 | 1,048,576 |
| Black hole slots | 2,000 | 2,000 |
| Additional memory allowance (MiB) | 15.56 | 255.56 |
| Requested memory (GiB) | 10 | 6 |

The first expansion reserves 8,192 bytes per extra black hole slot and
256 bytes per extra particle slot. The staging check adds this allowance
to 1.25 times the measured peak memory per rank. Later checks use the
measured peak from the larger allocation. Only a run can establish the
actual memory demand.

## Evidence and remaining checks

The [19 unit tests](unit_tests.txt) include two consecutive synthetic
QUMOND restarts with nine live black holes. They test stellar IDs,
parent and child limits, rejection of altered namelists, memory headroom
and scheduler dependencies. Run the following from the repository root.

```sh
cd provenance/tools
PYTHONPATH=../../tests /home/kjhan/miniconda3/bin/python -sB -m unittest -v \
    test_g451_original_workspace test_g451_epoch_chain test_g451_z29_rotation
```

Grammar job 1923478 tests the archived source tables and 20 synthetic
intervals at revision `2666abff7912249693b7edc988eb4acca9787401`.
Its [preflight](preflight.json) records the resource request.
Check `/gpfs/kjhan/RAR_QUMOND/analysis/g451_rank_epoch_1923478` for
the result. Before deploying this revision, also check the
[comparison of the two executable pairs](../g451_original_capacity_1923418/).
The original strict accretion log comparison failed. The unit tests
cannot determine how much the physical fields differ. The submitted
production chain still uses its previous revision at this writing.
