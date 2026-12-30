# Changing the MPI rank count for G451

A restart can use a different number of MPI ranks. The original G451 jobs asked lagRamses to keep the Hilbert domains from the checkpoint. That choice binds each domain to a rank. Launching a different number of tasks with the old scripts would leave the binding in place.

## What the reader does

For these builds, `RAR_HDF5_PRESERVE_HILBERT=1` requests the saved partition. To redistribute the original HDF5 file, the [reader](../patch/lagRamses/restore_hdf5.f90) requires `RAR_HDF5_PRESERVE_HILBERT=0` on every rank. The tested route uses a periodic three-dimensional Hilbert mesh. In ΛCDM the [stellar source record](../patch/lagRamses/stellar_ramses_runtime.f90) must agree with the writer count in the file header. The executable validates the remaining physics settings and writes the new rank count on subsequent output. The log must show the model, writer and reader counts, the reconstructed domains, particle exchange where applicable and load balancing. The [restart checker](tools/zoom_resume.py) takes `--reader-ranks` for this path.

For a file with stars, the updated reader also checks `RAR_HDF5_REPARTITION_STELLAR=1`. Moving QUMOND black holes requires the additional `RAR_HDF5_REPARTITION_QUMOND_SINK=1` option and the corresponding build. [Small stellar tests](results/g451_live_audit_1897478/) and a [two-black-hole test](results/g451_qbh_pair_1898299/) cover these cases. The [G451 production planner](tools/g451_rank_epoch.py) is restricted to the earlier state with no stellar or sink history. Reassess that assumption from the actual parent output before migrating a later galaxy.

## What failed in the comparisons

* **ΛCDM.** The original four-step check compared a counter for repeated visits to particle slots across mesh levels after cooling. This counter changes when finer lists join coarser lists on a different partition. [The corrected check](tools/g451_scale.py) still requires zero duplicates on the merged live lists. It tests the unique IDs and masses separately through the [particle comparison](tools/g451_l4_check.py).
* **QUMOND.** Large contributions cancel in the three components of net gas momentum. [Two sums over the same state](results/g451_q480_1898581/) can exceed the original relative tolerance. For a gas-only reference with independent high-precision sums, [the replay check](tools/zoom_rank_replay.py) verifies the reference against the parent, matches all 19 gas integrals across layouts and constrains the difference between ordinary and high-precision sums. Legacy runs without these sums keep their original status.
* **Offline conversion.** A separate [test with black holes](results/g451_rank_changes_1896170/) found that an older tool changed the sign of the cloud IDs. Direct restarts use the original file. A converted input cannot demonstrate that the native reader works at a different rank count.

## Evidence for a scheduling decision

| Native restart | Initial redshift | Time per update after startup | Relative L₂ difference in acceleration after four updates |
| --- | ---: | ---: | ---: |
| [ΛCDM 8 → 32](results/g451_l4_check_1897595/) | 58.832 | 206.75 → 73.05 s | 7.40 × 10⁻⁹ |
| [QUMOND 16 → 64](results/g451_q4_check_1897349/) | 48.982 | 449.67 → 121.27 s | 1.26 × 10⁻¹⁴ |

Each comparison uses the full box and an independent run at the original rank count. The times average updates two through four. Queue delays, refinement, memory requirements and feedback can change the expected benefit. The [128-rank ΛCDM experiment](results/g451_l128_1898609/) and [128-rank QUMOND input check](results/g451_q128_1898663/) distinguish initial data from evolved fields. A matching input alone does not qualify an allocation for production.

The [existing jobs](results/g451_q4_forecast_1897603/continuations.txt) have fixed scripts and executables. [Controller 1898584](results/g451_z24_1898579/) can plan the change to 32 and 64 ranks after the two redshift-29 parents and their measurements pass the checks. It does not modify earlier submissions.
