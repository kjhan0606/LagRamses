# Changing the MPI rank count for G451

A restart can use a different number of MPI ranks. The original G451 jobs asked lagRamses to keep the Hilbert domains from the checkpoint. That choice binds each domain to a rank. Launching a different number of tasks with the old scripts would leave the binding in place.

## Why the first 32-rank job aborted

Job [1895769](results/g451_rank_changes_1896170/1895769/policy.txt) read a [converted copy](results/g451_repack_1895712/) of the eight-rank ΛCDM output. Its [last log lines](results/g451_rank_changes_1896170/1895769/stopped.log) show a successful Poisson restore, followed by `stellar source restart identity mismatch or invalid source input` when the particle reader opened the stellar record. No time step had run. The first error preceded Slurm's cancellation of the MPI step.

Two pieces of metadata disagreed. The converter at `fa724ca8f` wrote 32 to `header/ncpu` and explicitly required a byte-for-byte copy of `particles/stellar_source_model_values`. The ΛCDM build at `057190887` had placed the original count of 8 in that array even before any stars formed. Thus the conversion passed its own checks and the reader rejected it. [A second conversion](results/g451_repack_1896246/layout.json) changed only entry 5,459,850 (zero-based) in the stellar record, verified the table digest and allowed [1896315](results/g451_scale_l32_1896315/) to complete its MPI steps.

[Grammar job 1899194](results/g451_writer_1899194/comparison.json) reopened both converted files and the original checkpoint read-only. It verified the [file hashes](results/g451_writer_1899194/checkpoints.sha256) and compared all 359 datasets (17,016,353,756 bytes) and 73 attributes between the conversions. The only difference in the HDF5 values was the single double above, which changed from 8 to 32. The rejected array matched the original eight-rank array byte for byte. The two conversions used the same stellar yields, particles, mesh, gas and gravity fields. This comparison concerns the two converted files. The original stores a different domain layout.

For production, use the original checkpoint. The ΛCDM reader change in `20d73850b` checks the stellar record against the writer count and allows an explicit change of domains. The QUMOND reader change in `c4343add4` handles a synchronized gas checkpoint. The [32-rank ΛCDM log](results/g451_l4_check_1897595/restore32.txt) and [64-rank QUMOND log](results/g451_qdirect_1897192/direct64.txt) show both counts. Each reader constructs new domains in memory.

## What the reader does

For these builds, `RAR_HDF5_PRESERVE_HILBERT=1` requests the saved partition. To redistribute the original HDF5 file, the [reader](../patch/lagRamses/restore_hdf5.f90) requires `RAR_HDF5_PRESERVE_HILBERT=0` on every rank. The tested route uses a periodic three-dimensional Hilbert mesh. In ΛCDM the [stellar source record](../patch/lagRamses/stellar_ramses_runtime.f90) must agree with the writer count in the file header. The executable validates the remaining physics settings and writes the new rank count on subsequent output. The log must show the model, writer and reader counts, the reconstructed domains, particle exchange where applicable and load balancing. The [restart checker](tools/zoom_resume.py) takes `--reader-ranks` for this path.

For a file with stars, the updated reader also checks `RAR_HDF5_REPARTITION_STELLAR=1`. Moving QUMOND black holes requires the additional `RAR_HDF5_REPARTITION_QUMOND_SINK=1` option and the corresponding build. [Small stellar tests](results/g451_live_audit_1897478/) and a [two-black-hole test](results/g451_qbh_pair_1898299/) cover these cases. The [G451 production planner](tools/g451_rank_epoch.py) is restricted to the earlier state with no stellar or sink history. Reassess that assumption from the actual parent output before migrating a later galaxy.

## Reading the next output

The [scheduled-output test](results/g451_live_epoch_check_1899696/) followed a small ΛCDM calculation with stars and a black hole through an 8 → 16 → 16 restart. The first 16-rank output recorded 16 in both locations. The second restart passed the original source check. At the next output, the gas density and acceleration matched those of the continuous calculation exactly. Two QUMOND controls tested the next output at fixed MPI size. These tests use the same executables as the planned G451 transition.

The test also reproduced an inventory failure when a small control disabled the production setting `RAR_MERGED_AGN_INVENTORY=1`. The all-level count missed particles on the first restored step. With this setting enabled the diagnostic counted all 3,164 particles on both sides of the restart. The independent tree records also accounted for all particles in the first run. The comparison now checks both observations without changing the tolerance.

## What failed in the comparisons

Check the simulation step and the batch exit codes separately. [ΛCDM jobs 1896315 and 1896551](results/g451_l128_1898609/slurm.psv) and [QUMOND job 1895771](results/g451_q480_1898581/accounting.psv) all returned zero from the MPI executable. Their comparisons then stopped the batch scripts. Keep these failed states in the record. The four-update tests below used independent runs to compare the evolved fields.

* **ΛCDM.** The original four-step check compared a counter for repeated visits to particle slots across mesh levels after cooling. This counter changes when finer lists join coarser lists on a different partition. [The corrected check](tools/g451_scale.py) still requires zero duplicates on the merged live lists. It tests the unique IDs and masses separately through the [particle comparison](tools/g451_l4_check.py).
* **QUMOND.** Large contributions cancel in the three components of net gas momentum. [Two sums over the same state](results/g451_q480_1898581/) can exceed the original relative tolerance. For a gas-only reference with independent high-precision sums, [the replay check](tools/zoom_rank_replay.py) verifies the reference against the parent, matches all 19 gas integrals across layouts and constrains the difference between ordinary and high-precision sums. Legacy runs without these sums keep their original status.
* **Offline conversion.** A separate [test with black holes](results/g451_rank_changes_1896170/) found that an older tool changed the sign of the cloud IDs. Direct restarts use the original file. A converted input cannot demonstrate that the native reader works at a different rank count.

## Evidence for a scheduling decision

| Native restart | Initial redshift | Time per update after startup | Relative L₂ difference in acceleration after four updates |
| --- | ---: | ---: | ---: |
| [ΛCDM 8 → 32](results/g451_l4_check_1897595/) | 58.832 | 206.75 → 73.05 s | 7.40 × 10⁻⁹ |
| [QUMOND 16 → 64](results/g451_q4_check_1897349/) | 48.982 | 449.67 → 121.27 s | 1.26 × 10⁻¹⁴ |

Each comparison uses the full box and an independent run at the original rank count. The times average updates two through four. Queue delays, refinement, memory requirements and feedback can change the expected benefit. The [128-rank ΛCDM experiment](results/g451_l128_1898609/) and [128-rank QUMOND input check](results/g451_q128_1898663/) distinguish initial data from evolved fields. A matching input alone does not qualify an allocation for production.

The [existing jobs through redshift 39](results/g451_q4_forecast_1897603/continuations.txt) have fixed scripts and executables. The original [controller 1898584](results/g451_z24_1898579/) was designed to change the rank counts after redshift 29. It is now part of the standby schedule.

## Checks before a future allocation

The [writer check](tools/g451_writer.py) compares the header, Hilbert boundaries, AMR counts, particle counts and full stellar source record against the expected writer. The two builds store different endings to the stellar record. Only ΛCDM stores an MPI size there. The new [restart planner](tools/g451_rank_epoch.py) calls this check before staging a binary and again on the output, where the rank count must equal the size of the run that just finished.

[Job 1899274](results/g451_rank_epoch_1899274/staging.json) tested the existing redshift-29 transition and an optional earlier transition at redshift 39. The latter would use 8 → 32 → 32 ranks for ΛCDM and 16 → 64 → 64 for QUMOND. The first transition rebuilds the domains. The second reuses them. These tests combined example headers with archived stellar arrays and checked the resulting decks. They did not evolve gas. Job 1899247 had stopped because the negative test expected an assertion when the new check raised a specific writer error. The corrected test requires the exact error and both counts.

[Job 1899285](results/g451_z24_1899285/checks.json) simulated the original scheduling paths with the updated checks. Both passed, including the optional stop for QUMOND at redshift 34. [Job 1899441](results/g451_ranked_1899441/ranked.json) then tested the earlier transition and the use of measured high-rank costs at redshift 29.

[Controller 1899452](results/g451_q4_forecast_1899472/) is queued to evaluate the earlier transition after the redshift-39 analysis. The [Slurm record](results/g451_q4_forecast_1899472/queue.txt) shows how the original controllers depend on its outcome. The 32- and 64-rank production jobs can only be submitted after the measurements pass.
