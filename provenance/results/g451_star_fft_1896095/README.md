# Distributed QUMOND gravity after the first stars form

Grammar job 1896095 completed both restarts in [36 seconds](accounting.psv) on 30 December 2026. The [production executable](../g451_scale_check_1895780/) and the [candidate with sparse FFT communication](../g451_fft_check_1895905/) each advanced the same four-rank [stellar control](../peak_qmpi_1791735/) from step 192 through 199. We compared their step-200 checkpoints. The control starts with 83 primordial stars. These stars belong to a synthetic gas box. The G451 zoom has a different grid, star formation threshold and time step.

## What the comparison tests

The [batch script](job.sbatch) selected distributed FFTs in both runs and enabled the sparse exchange only in the second. Both runs used the control's cloud width of 1/32, step size of 0.0025 and original initial guess. We kept the same source tables, Hilbert domains and rank count. Stellar birth and feedback records were enabled in both runs. The test made no changes to the zoom checkpoints.

The [comparison](pair.json) matched all 226 HDF5 datasets element by element, including 28 gravitational and 133 hydrodynamic arrays. All 17 field reports and eight integration clocks agreed. The largest linear residual was 7.49 × 10⁻¹⁰. Stars 84 and 85 formed at steps 192 and 194 in both runs. We matched their birth masses and metallicities to their saved particle records.

The [reference](reference/ledger.json) and [sparse](sparse/ledger.json) histories each reproduced all 676 stellar updates through the endpoint. Eight stars returned mass and energy during 62 updates. The historical [uninterrupted run](../peak_qmpi_check_1791736/) gave the same source masses and energies. Relative to that run, the [largest component error](sparse/fields.json) in the final acceleration was 8.14 × 10⁻¹⁵ or less, where each error is the maximum absolute difference divided by the component's maximum absolute value. All the returns occurred on one rank. No star had positive metallicity and no sink formed. This test leaves transfer across ranks, enriched stars and active black holes untested.

## Implications for G451

On the 8³ base grid, the sparse exchange returned 35.94 per cent of the values that full replication would return. The count includes local deliveries and excludes FFT transposes and communication during setup. The seven step times after startup averaged 0.203 and 0.207 seconds for full and sparse exchange, respectively. One pair at this size gives no evidence for a speed increase. The [16-rank test](../g451_fft_pair_1895955/) addresses the actual G451 mesh.

The [initial script](../../tools/g451_first_step.sbatch) inherited the eight ΛCDM ranks and sixteen QUMOND ranks of the earlier hydrodynamic tests. Both executables [check the saved Hilbert partition](../../../patch/lagRamses/restore_hdf5.f90) when they load the restart. Increasing the Slurm task count alone would fail this check. The [32- and 64-rank tests](../g451_scale_check_1895780/) use separate, repartitioned pre-stellar copies. Neither those copies nor this four-rank test establishes that a checkpoint with stars can migrate to a different number of ranks.

Future [G451 restarts](../../tools/g451_resume.sbatch) using the revised script log QUMOND birth events as ΛCDM already does. The [shell check](switches.txt) confirms that the additional switch applies only to G451 QUMOND. It leaves per-update feedback logging off there. This change does not affect previously submitted jobs. The sparse exchange remains off by default.

## Files

Run `sha256sum --strict -c artifacts.sha256` here to verify the archive. The [Grammar manifest](grammar.sha256) covers the files produced by the job. Logs and executables remain in the isolated directories listed in [the output policy](policy.txt) and [parent manifest](parents.sha256). The [cleanup record](cleanup.json) covers only the two newly written step-200 outputs after evaluation. Their [hashes](raw.sha256) and effective inputs are archived. The shared step-192 and historical step-200 checkpoints were unchanged.
