# Changing MPI size with stars in a native HDF5 checkpoint

A restart can change the number of MPI ranks. In the G451 builds, the old reader assumed that the writer and reader shared the Hilbert partition. The ΛCDM stellar source record also encodes the number of ranks that wrote the file. The [native ΛCDM test](../g451_direct_1897120/) and [native QUMOND test](../g451_qdirect_1897192/) read the original G451 checkpoints on 32 and 64 ranks, respectively. Those tests preceded star formation. The [earlier failure report](../g451_rank_changes_1896170/) explains how a separate conversion lost the sign of the sink cloud IDs. A [particle audit](../g451_visit_diff_1897017/) also found that the diagnostic counted repeated tree visits differently across decompositions.

## What the reader does

The [reader](../../../patch/lagRamses/restore_hdf5.f90) checks the source metadata against the writer count in the HDF5 header. For these specific G451 builds, setting `RAR_HDF5_PRESERVE_HILBERT=0` requests a new partition. Moving a stellar catalogue also requires `RAR_HDF5_REPARTITION_STELLAR=1` on every rank. The reader distributes the AMR mesh, checks the species codes and sends particles to their new spatial owners before building the lists. In ΛCDM it checks each cloud ID against the negative sink indices. QUMOND still refuses a change in MPI size with a history of black holes. No test here changes the initial conditions, feedback model or production queue.

## Which particles survived the restart

Each pair read one unmodified checkpoint twice with the same executable. The [QUMOND control](../g451_live_q_1897456/comparison.json) increased the rank count from 4 to 8. It started with 83 stars and finished with 85 after eight updates. All 676 Population III updates agreed on the release time, mass and energy. The [ΛCDM control](../g451_live_l_1897475/comparison.json) increased the rank count from 8 to 16. Both arms followed the same 960 dark matter particles, 75 initial stars, one black hole and 2,109 cloud particles for two updates. All 153 Population III updates occurred at the same integer steps. Both arms ended with 126 stars.

The [star formation routine](../../../patch/lagRamses/star_formation.kjhan.f90#L296-L324) assigns a prefix of the new IDs to each rank. For ΛCDM, 27 of 51 new stars therefore had different labels. All 51 matched one to one by periodic position and birth step. The largest offset at the final time was 8.76 × 10⁻¹⁰ box lengths, while the nearest alternate match was at least 0.0883 box lengths away. No existing particle changed its ID. These small controls contain stars by construction. They do not date star formation in G451 or test remote deposition of positive stellar returns.

## A misleading text header in the ΛCDM production output

The [audit](results.json) checked the original G451 file at step 572 against its recorded SHA-256 digest. The HDF5 species array contains 51,043,042 dark matter particles, zero stars and zero clouds. The text header instead listed zero dark matter particles and 51,043,042 clouds. The HDF5 reader had left `nDM` at its initial value of zero. The [header writer](../../../patch/lagRamses/output_amr.kjhan.f90#L1131-L1146) subtracts this counter and the number of stars from the particle total to infer the number of clouds.

The corrected reader counts dark matter tags across MPI ranks after the particle exchange. [Both corrected headers](../g451_live_l_1897475/header.json) match all five HDF5 counts. The complete comparison JSON files from [before](../g451_live_l_1897457/comparison.json) and [after](../g451_live_l_1897475/comparison.json) this fix agree byte for byte. The existing production binaries and files are unchanged. Read particle species from HDF5 in their outputs.

## Sensitivity to the fine Poisson solve

The [comparison](../../tools/g451_stellar_ranks.py) aligns grids by position. On each level it divides the maximum absolute field difference by the largest absolute reference value for that field, with a floor of 10⁻³⁰. The table gives the largest such ratio across levels and components. These are short restart differences, with no claim about long-term accuracy.

| Pair | Density | All gas variables | Acceleration | Potential |
| --- | ---: | ---: | ---: | ---: |
| [QUMOND 4 → 8](results.json) | 1.99 × 10⁻¹⁶ | 7.36 × 10⁻¹⁶ | 7.39 × 10⁻¹⁶ | 3.39 × 10⁻¹⁶ |
| [ΛCDM 8 → 16, ε = 10⁻⁴](results.json) | 4.53 × 10⁻⁸ | 7.64 × 10⁻⁶ | 1.50 × 10⁻⁵ | 8.19 × 10⁻⁶ |
| [ΛCDM 8 → 16, ε = 10⁻⁸](../g451_live_l_1897486/metrics.json) | 1.39 × 10⁻⁹ | 1.28 × 10⁻⁷ | 3.63 × 10⁻⁸ | 2.06 × 10⁻⁸ |

Only the requested Poisson tolerance changed in the ΛCDM decks. The allocations also differed. The [logs](restore.txt) show five fine multigrid iterations per solve in the original pair and seven or eight in the tighter pair. The [solver](../../../patch/lagRamses/multigrid_fine_commons.f90#L915-L920) can also stop at an absolute residual floor. The latter pair reached relative residuals from 3.70 × 10⁻⁸ to 2.91 × 10⁻⁷. The change in tolerance strongly reduced the acceleration discrepancy. This result does not establish a production tolerance or give a bound for a fully formed disc.

## Reproduction

The [Slurm records](slurm.psv) identify each build and measurement. Each run directory contains its script, effective inputs, MPI settings, checksums and compact measurements. Use `sha256sum --strict -c grammar.sha256` in each archived directory and `sha256sum --strict -c evidence.sha256` here. The [cleanup manifest](cleanup.json) covers only the new output 00002 of each short stellar control. All shared input checkpoints and the independent G451 comparison at redshift 48.982 remain outside that list.
