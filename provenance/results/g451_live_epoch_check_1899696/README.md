# Live particles at two successive output times

The G451 [ΛCDM](../g451_live_build_l_1897471/) and [QUMOND](../g451_qdirect_build_1897171/) readers ran on small cosmological controls. These runs test a restart after star formation. The stars and black holes belong to the controls and give no evidence for a galaxy in G451.

## Rank count and particle lists

[Job 1899615](../g451_live_epoch_1899615/policy.txt) ran three trajectories per case. One continued past the first scheduled output. A second stopped there and a third restarted from that file. In ΛCDM both trajectories initially read an eight-rank file containing 960 dark matter particles, 75 stars and one black hole with 2,109 cloud particles. Both evolved on 16 ranks. [The new file](l.json) had 16 in the header and at index 5,459,850 of the source record. Undoing that one change recovered every byte of the original stellar record. The [second restart](../g451_live_epoch_1899681/l/resume/steps.txt) used 16 ranks and passed the stellar identity check.

The first comparison [failed](1899646.txt) in seven columns of the pre-AGN inventory at step 4. The small test had disabled the merged inventory used in production. The [all-level traversal](../../../patch/cuRamses/diag_eint.f90) can revisit child lists after a merge and miss particles on reception grids. It reported 1,922 repeated visits before stopping. After restoring the file it found only 784 dark matter particles, 61 stars and 1,525 cloud particles.

[Job 1899681](../g451_live_epoch_1899681/policy.txt) repeated the two short ΛCDM segments with the same binary and identical namelists. Among the physics and diagnostic switches only `RAR_MERGED_AGN_INVENTORY=1` changed. This traversal follows live base lists on both local and reception grids. It counted 960 dark matter particles, 95 stars and 2,109 cloud particles on both sides of the restart. No visit was repeated. Independent particle tree records give these counts in both tests, even when the all-level inventory undercounted them. The [checker](../../tools/g451_live_epoch_check.py) requires the original seven failures, then applies the original overlap tolerance to the merged inventory. It also checks the headers against the HDF5 species, individual star IDs, the stellar tables, cloud mass by black hole and the AMR hierarchy.

## Matched outputs

[Job 1899696](slurm.psv) compared the continuous and restarted trajectories at the same scale factors. Both QUMOND tests used four ranks throughout. The second QUMOND case formed two black holes from enriched gas. For ΛCDM the continuous trajectory came from 1899615 and the split trajectory from 1899681. The comparison also includes the split trajectory from 1899615. The AGN call in the ΛCDM time step follows the dump. We exclude the call after each terminal dump when adding the energy supplied before the saved epoch.

| Small control | MPI ranks | First and final scale factors | Stars | Black holes at end | Final gas density | Final acceleration |
|---|---|---|---|---|---|---|
| [ΛCDM](l.json) | 8 → 16 → 16 | 0.026, 0.027 | 95 → 111 | 1 | 0 | 0 |
| [QUMOND with primordial stars](q.json) | 4 → 4 | 0.020311, 0.020317 | 85 → 85 | 0 | 8.34 × 10⁻¹⁵ | 3.70 × 10⁻¹⁵ |
| [QUMOND with black holes](b.json) | 4 → 4 | 0.02012, 0.02024 | 33 → 65 | 2 | 4.23 × 10⁻¹³ | 3.08 × 10⁻¹³ |

For each field and level we divide the maximum absolute difference by the maximum absolute continuous value, with a floor of 10⁻³⁰. The table gives the largest ratio across levels and, for acceleration, across components. Zero means the stored values agree exactly. The full-box G451 comparisons use a different, volume-weighted norm. [The summary](summary.json) includes total stellar returns, all eleven elements and gas heating. The total returned mass and the final stellar and black hole masses agree in all three cases. The maximum scaled differences across all gas fields are 7.29 × 10⁻¹⁷, 3.02 × 10⁻¹⁰ and 1.90 × 10⁻⁹, respectively.

The tests cover one further ΛCDM update and four QUMOND updates after restoring the intermediate output. They do not establish long-term convergence or qualify the production QUMOND reader to change ranks with live particles. The [G451 production planner](../../tools/g451_rank_epoch.py) still requires an actual checkpoint with no stellar or sink history before it changes the partition.

Use `bash verify.sh` in this directory to verify the original Grammar manifest. The script reads the checker and its imports from the recorded Git revision. The two hydro directories preserve the effective inputs, execution logs by digest and selected restart lines. The [cleanup record](cleanup.json) identifies the temporary outputs removed after comparison.
