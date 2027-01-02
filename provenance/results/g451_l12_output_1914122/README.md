# QUMOND gas in the new G451 L12 control at redshift 84.471

[Grammar job 1914122](receipt.psv) evolved gas from redshift 99 to
a = 0.011699877790578905 in 160 steps. The 16 ranks used 29,312 s
of wall time including startup and validation. The last twelve steps
averaged 180.93 s each. The job wrote [one checkpoint](checkpoint.sha256)
of 10,871,050,608 bytes and no backup. The [output](summary.json)
contains 48,583,578 leaf cells, no collisionless particles, no stellar
births and no black holes. There is no stellar frame for a rotation curve.

## Sensitivity to the initial setup

The [original QUMOND output](archive_q.json) and the [new control](summary.json)
use the same expansion factor, initial maximum level and executable.
They use [different initial fields](../g451_shared_ic_fields_1913665/)
and different clocks to trigger output.

| Quantity | Original 1801899 | Common input 1914122 |
| --- | ---: | ---: |
| Leaf cells | 48,444,026 | 48,583,578 |
| Leaf cells with a tracer fraction above 0.5 | 30,902,928 | 30,650,861 |
| Tagged mass in box units | 0.000449612724 | 0.000445945343 |
| Peak hydrogen density in those cells (cm⁻³) | 0.120196589 | 0.120196592 |

The two peaks agree to seven significant figures. The tagged masses
already differed at the [first step](../g451_l12_start_1914121/).
Peak densities alone do not establish that the same material or
location produced each maximum. [Job 1924880](../g451_l12_expansion_1924880/)
will compare the gas in the same comoving cells in both cosmologies.
The [queue](next.psv) shows that it now needs only ΛCDM job 1914121.
The [comparison with L13](../g451_ic_resolution_1913906_1913926/)
also needs both L13 outputs. The [original QUMOND continuation to
redshift 29](../g451_z29_q_1913546/) uses a different sequence of runs.

## Numerical checks

The [log check](audit.json) covers 321 field records and 2,080 pairs
of cooling records. The largest relative changes from the first gas
inventory were 2.00 × 10⁻¹⁴ for all gas and 9.45 × 10⁻¹⁴ for tagged
gas. The largest solver residual was 9.65 × 10⁻¹⁰. These residuals
test the discrete equations. They do not bound force errors at mesh
refinement boundaries. The standard energy column does not include
the [composite gravitational energy](../g451_qumond_energy_1913546/).

We independently [checked](verified.txt) the full HDF5 digest and
the header against the writer's manifest. The test of reading this
specific file for continued evolution still lies ahead. The binary
output stays in the run directory on GPFS. The compressed header
preserves the original bytes. To check this archive and replay the
audit from the 16 logs where GPFS is mounted, run

```bash
sha256sum --strict -c bundle.sha256
OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -IsB verify.py | cmp - audit.json
(cd /gpfs/kjhan/RAR_QUMOND/runs/g451_l12_epoch_q_1914122 && sha256sum --strict -c checkpoint.sha256)
```
