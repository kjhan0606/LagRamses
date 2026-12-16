# Internal energy transitions before the first four Group 480 pressure corrections

Grammar 1763568 at ec4f1982 used [the diagnostic binary](../g480_origin_1763552/README.md) and [the staged four-step configuration](../g480_origin_run_1763567/README.md). The effective file /gpfs/kjhan/RAR_QUMOND/runs/g480_origin_run_1763568/zoom/effective.nml matched preflight. No snapshots or backups were written. The [audit](../../tools/g480_origin.py) compares the initial density, synchronized gas and particle inventories, thermal calls and pressure corrections with the corresponding prefix of the [12-step calculation](../g480_pfix_run_1763411/README.md).

The [cell counts](zoom/origin.csv) track the old state, the post-transport state after reverse exchange, the conservative state after the gravity source, and the state after pressure replacement. Region 2 selects tracer density above half of the updated gas density. This traces the initial mask and does not measure a bound galaxy. The [regional results](zoom/summary.json) count repeated visits. The affected gas fraction weights each visit by gas mass and proper duration. Absolute energy sums in erg include each update once.

| Quantity | Complement | Marked gas |
|---|---:|---:|
| Leaf updates | 96,592,315 | 190,203,062 |
| Positive to nonpositive by end of transport | 3,980,918 | 747,315 |
| New nonpositive states at the gravity source | 0 | 0 |
| Recovered at the gravity source | 0 | 0 |
| Nonpositive after replacement | 0 | 0 |
| Affected mass times duration fraction | 5.987% | 0.4141% |
| Replacement energy (erg) | 1.0300 × 10⁵⁷ | 6.5103 × 10⁵² |
| Negative deficit divided by replacement | 54.43% | 44.60% |

Both regions began each measured transport update with positive internal energies. All 4,728,233 nonpositive states appeared by the end of transport. The summed absolute change across the subsequent gravity source relative to the absolute post-transport internal energy was below 5 × 10⁻¹⁴ in each region. This isolates the local momentum kick. The flux calculation itself includes a gravity predictor in patch/cuRamses/umuscl.kjhan.f90 lines 1416–1423, and the diagnostic follows reverse exchange. Neither prediction nor boundary transfer is excluded as a cause. The marked share of affected gas is much lower during this early interval. Do not extend that result to the remaining eight steps or the final galaxy.

Verify the archived records with `sha256sum -c --ignore-missing inputs.sha256 artifacts.sha256`.
