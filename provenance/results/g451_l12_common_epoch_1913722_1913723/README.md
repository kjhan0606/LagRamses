# G451 common-input L12 evolution to redshift 84.470978

The original G451 L12 series and the new L13 hierarchy differ in
their [initial density fields](../g451_shared_ic_fields_1913664/).
These controls start from the L12 view of the new hierarchy. They use
the binaries, gas chemistry, hydrodynamics, gravity and source
settings of the verified L12 reader steps. The ΛCDM and QUMOND
controls keep the corresponding L13 model's HLLC flux and slope
limiter. We checked the archived reader and L13 input decks. The
differences concern the refinement map, mass thresholds, output
clocks and allocation limits.

| Model | First-step prerequisite | Control job | MPI ranks | GiB per rank | Wall limit |
|---|---:|---:|---:|---:|---:|
| ΛCDM | 1912086 | 1913722 | 8 | 20 | 20 h |
| QUMOND | 1912087 | 1913723 | 16 | 16 | 16 h |

Each [registered job](submissions.psv) schedules one checkpoint at
`a = 0.011699877790578905` with zero backups. The archival L12
reference checkpoints occupy 17.04 GB for ΛCDM and 10.84 GB for
QUMOND. The runner estimates the new dump size from the corresponding
first-step inventory. It also checks current free space and uses
the new MPI accounting and the archival full-run times to check the
requested resources before starting evolution. The effective decks
will be written at:

- `/gpfs/kjhan/RAR_QUMOND/runs/g451_l12_epoch_l_1913722/effective.nml`
- `/gpfs/kjhan/RAR_QUMOND/runs/g451_l12_epoch_q_1913723/effective.nml`

The [replay](clock_and_resource_test.txt) used the archived reader
decks and historical G451 accounting. It verified the same fixed
output time, rejection of insufficient memory and wall time, and the
unchanged legacy QUMOND periodic-output option. The submitted jobs
require the actual common-input reader results. Their checkpoint
validation measures the initial inventories again and verifies the
output clock, solver state and rank count.
