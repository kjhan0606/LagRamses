# Matching G451 across two ΛCDM layouts

[Grammar job 1897587](job.sbatch) read the original eight-rank G451 checkpoint and the [32-rank copy](../g451_repack_1896246/layout.json) at step 572, redshift 58.832. Both files describe a single physical state. A change in the file order must leave every tested value unchanged.

The [mesh comparison](cells.json) matched octs by level and integer coordinates and required identical refinement masks. In total 6,976,581 octs occupied different rows in the two files. All 52,667,756 leaf cells matched. Of these, 30,824,493 had a zoom tracer fraction above one half. The maximum differences in all 18 gas variables, gravitational potential and each acceleration component were zero. This also gave zero volume-weighted velocity and acceleration differences in the whole volume and the tagged region.

The [particle comparison](particles.json) read the entire signed ID word for each of the 51,043,042 dark matter particles. Both permutations included each original ID exactly once. The particles agreed in mass, level, periodic position and velocity. Of these, 32,763,848 particles had the minimum particle mass. This count covers the box and does not measure the membership of a galaxy.

## Native integrations

The [paired test](../../tools/g451_l4.sbatch) uses [build 1897471](../g451_live_build_l_1897471/) in both runs. Both read the eight-rank file directly. The code restores the original partition for job 1897531 and redistributes the mesh and particles on 32 ranks for job 1897532. Both jobs request one temporary output on step 576, after four coarse updates. The two decks share a digest of `82524271b772e3b724cbb24fc9070ee8cdba9285160d9e6a369e5dab767aa3cc`. The output budget of 20 GiB per job covers the 17,016,522,480-byte parent file and potential growth. No production checkpoint is replaced.

The [paired check](../../tools/g451_l4_check.py), job 1897595, requires both integrations to succeed. The exact permutation check here tests the comparison method only. The separate paired check measures how the solutions evolve under the two decompositions.

Run `sha256sum --strict -c grammar.sha256` in this directory to verify the archived job products.
