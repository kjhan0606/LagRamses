# Changing the MPI rank count for G451

A restart can use a different number of MPI ranks. The original G451 jobs asked lagRamses to keep the Hilbert domains from the checkpoint. That choice binds each domain to a rank. Launching a different number of tasks with the old scripts would leave the binding in place.

## Why the first 32-rank job aborted

Job [1895769](results/g451_rank_changes_1896170/1895769/policy.txt) read a [converted copy](results/g451_repack_1895712/) of the eight-rank ΛCDM output. Its [last log lines](results/g451_rank_changes_1896170/1895769/stopped.log) show a successful Poisson restore, followed by `stellar source restart identity mismatch or invalid source input` when the particle reader opened the stellar record. No time step had run. The first error preceded Slurm's cancellation of the MPI step.

Two pieces of metadata disagreed. The converter at `fa724ca8f` wrote 32 to `header/ncpu` and explicitly required a byte-for-byte copy of `particles/stellar_source_model_values`. The ΛCDM build at `057190887` had placed the original count of 8 in that array even before any stars formed. Thus the conversion passed its own checks and the reader rejected it. [A second conversion](results/g451_repack_1896246/layout.json) changed only entry 5,459,850 (zero-based) in the stellar record, verified the table digest and allowed [1896315](results/g451_scale_l32_1896315/) to complete its MPI steps.

[Grammar job 1899194](results/g451_writer_1899194/comparison.json) reopened both converted files and the original checkpoint read-only. It verified the [file hashes](results/g451_writer_1899194/checkpoints.sha256) and compared all 359 datasets (17,016,353,756 bytes) and 73 attributes between the conversions. The only difference in the HDF5 values was the single double above, which changed from 8 to 32. The rejected array matched the original eight-rank array byte for byte. The two conversions used the same stellar yields, particles, mesh, gas and gravity fields. This comparison concerns the two converted files. The original stores a different domain layout.

For production, use the original checkpoint. The ΛCDM reader change in `20d73850b` checks the stellar record against the writer count and allows an explicit change of domains. The QUMOND reader change in `c4343add4` handles a synchronized gas checkpoint. The [32-rank ΛCDM log](results/g451_l4_check_1897595/restore32.txt) and [64-rank QUMOND log](results/g451_qdirect_1897192/direct64.txt) show both counts. Each reader constructs new domains in memory.

## What the reader does

For these builds, `RAR_HDF5_PRESERVE_HILBERT=1` requests the saved partition. To redistribute the original HDF5 file, the [reader](../patch/lagRamses/restore_hdf5.f90) requires `RAR_HDF5_PRESERVE_HILBERT=0` on every rank. The tested route uses a periodic three-dimensional Hilbert mesh. In ΛCDM the [stellar source record](../patch/lagRamses/stellar_ramses_runtime.f90) must agree with the writer count in the file header. The executable validates the remaining physics settings and writes the new rank count on subsequent output. The log must show the model, writer and reader counts, the reconstructed domains, particle exchange where applicable and load balancing. The [restart checker](tools/zoom_resume.py) takes `--reader-ranks` for this path.

For a file with stars, the updated reader also checks `RAR_HDF5_REPARTITION_STELLAR=1`. Moving QUMOND black holes requires the additional `RAR_HDF5_REPARTITION_QUMOND_SINK=1` option and the corresponding build. [Small stellar tests](results/g451_live_audit_1897478/) and a [two-black-hole test](results/g451_qbh_pair_1898299/) cover these cases. The [G451 production planner](tools/g451_rank_epoch.py) permits a **change** in rank count only when the parent has no stellar or sink history. Separate options preserve the domains once stars form.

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

## Continuing on the same domains after stars form

The queued controller uses its own revision, `b83168757`. It stops before a new submission if it finds a stellar or sink history at a proposed transition. If the higher rank counts are already in use, the optional [fixed-size routes](tools/g451_resume.sbatch) can continue on 32 ranks for ΛCDM and 64 for QUMOND. The option `--same-z29` advances to redshift 24 and `--same-z24` advances to redshift 19. Each interval has one scheduled output and no backup. Neither option changes particle ownership at restart.

The [preflight](tools/g451_same.sbatch) takes the revision, source redshift, ΛCDM job, QUMOND job and paired analysis job in that order. It checks both complete outputs against the paired measurement and writes the two effective input files and their hashes. It submits no jobs. The [budget](tools/g451_same.py) uses the last four and twelve full steps of each parent, accounting for startup and final output. Each estimate must fit 512 steps and finish in under 46 hours. Each rank must have at least 1.25 times the previous sampled peak memory. Review the estimates, the queue, the storage and the actual input files before any submission.

[Job 1899806](results/g451_rank_epoch_1899806/staging.json) checked both intervals with synthetic particles and archived stellar tables. It rejected stars on the original gas-only continuation in both models, a cloud ID with the wrong sign, a negative AGN energy and a missing birth record in either model. [Job 1899900](results/g451_rank_epoch_1899900/staging.json) added synthetic clocks. Both input files agreed byte for byte with the files recreated by the command-line planner at each boundary. The test also rejected a QUMOND memory estimate with too little headroom. These jobs did not run hydro.

[Job 1899948](results/g451_ranked_1899948/ranked.json) simulated both scheduling paths with the updated scripts. The tests included a duplicate continuation identified by job name and another identified by the restart option. No child job was submitted. The tests left the script and dependencies of 1899452 unchanged.

[Job 1899830](results/g451_population_1899830/population.json) read archived small boxes. The ΛCDM control had 75 old stars, 51 new stars and one black hole. The QUMOND control and restart each had 83 old stars and two new ones. Both QUMOND runs gave the same birth mass, stellar mass loss and final stellar mass. The mass budget covers the full box. A separate old ΛCDM restart failed the text header check as expected. A missing black hole ID requires a merger audit.

[Job 1899844](results/g451_pair_update_1899844/report.json) reread the two actual G451 outputs at redshift 58.832. Both contained zero stars and zero sinks. The report and measurements matched job 1885390 byte for byte, as did the sample table after decompression.

## Separating the rank change from the gravity update

The ΛCDM output stores the acceleration before the next Poisson solve. Compare like phases when testing a restart. [Job 1900233](results/g451_force_clock_pair_1900233/) compared the original eight-rank layout with direct redistribution to 32 ranks at step 572. The two runs agreed exactly on all eight fields at 3,138 sampled leaves before gravity synchronization. After both runs updated gravity, the largest difference in median inward acceleration at the ΛCDM gas peak was 1.26 × 10⁻⁹ dex over 0.5–8 proper kpc. Refreshing the saved field on eight ranks changed this quantity by up to 0.00120 dex. This test covers one pre-stellar output. A rotation curve from a later galaxy needs its own check of the force and velocity evaluation times.

## Extra AMR storage during a QUMOND restart

The first L13 QUMOND step reported 73.4 percent grid occupancy.
The integration uses a fixed allocation and preserves its MPI
domains. If refinement approaches that allocation, the same
checkpoint may need more space for AMR grids at the next restart.
We test this change before using it on the zoom.

Grammar job 1920177 reads the small QUMOND checkpoint from job
1919507 at step 4. It uses the same four MPI ranks, Hilbert domains,
executable, and physics as the archived continuation. The new
namelist raises the limit from 30,016 to 37,568 grid slots per rank.
At step 8 the comparison checks gas and gravity fields, stellar
and black hole records, and the budgets for stellar returns and
AGN energy deposition. The input and reference output match the
archived digests. [Archived calculation](results/g451_q_transition_1919507/README.md)
and [test script](tools/g451_q_grid_restart.sbatch).

The accepted job requests 2 GiB per rank and at most five minutes.
It schedules one snapshot of about 43 MiB at \(a=0.02024\), with
zero backups. The output policy is in
`/gpfs/kjhan/RAR_QUMOND/runs/g451_q_grid_restart_QJkF5Lu4/output_policy.txt`
and the submission record is in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_q_grid_restart_submission_zrMg5Fgd`.
The test was pending at registration.

## Reusing the gravity field at an unchanged QUMOND endpoint

The first L13 QUMOND step published gravity at code time
\(t=-76.8039181093036\) twice. The first solve at that time took
27 iterations for each potential. The update after the stellar
source pass took zero iterations and reported the same printed
force norm. The step ended with zero stars and black holes.
The second publication still assembled the source and
reconstructed the force. The published timers cover several
endpoint operations together, so the separate saving needs a
paired measurement. [L13 pilot](results/g451_l13_subgrid_contract_1914693_1914869/README.md).

The opt-in path uses the converged field only when every rank
confirms the same time, scale factor, mesh and gas density and
an empty particle and black hole roster. It validates the gas
state before checking whether the field is reusable. It keeps
the source generation and the saved force time history in
the ordinary publication sequence. New stars or sink particles,
changes in density, and a rebuilt mesh use the full solver.
[QUMOND runtime](../patch/lagRamses/qumond_composite_runtime.f90).

Grammar job 1920627 compares both code paths using the same
binary with four MPI ranks. One pair evolves the small gas mesh
with an empty roster. The other uses the archived star and black
hole seeding input, where stars already form on one rank at the
first endpoint. It compares the native snapshots and measures
the elapsed time in each arm. The job requests 16 GiB in total
and 12 minutes. Each arm saves one step-8 snapshot of about
43 MiB and zero backups. The effective inputs are under
`/gpfs/kjhan/RAR_QUMOND/runs/g451_q_force_reuse_CmAdvvU1`.
The submission manifest is under
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_q_force_reuse_submission_Ti30mtzQ`.
The test was pending at registration. [Regression script](tools/g451_q_force_reuse.sbatch).
