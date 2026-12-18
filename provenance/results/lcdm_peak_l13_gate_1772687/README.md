# L13 ΛCDM control at z = 99 — first step has not cleared validation

The executable completed one step with no snapshot or backup. The original
audit failed because it equated the raw mask with the buffered L13 population.
Grammar 1772745 reproduced the five refined grid counts using face-neighbour
thresholds (1, 2, 2) at each smoothing pass. At L13 the result is 3,971,591
octs or 31,772,728 cells, compared with 30,114,000 raw tagged cells.
The full hierarchy predicts 49,953,121 initial particles across eight ranks.
These numbers describe the box, not a formed galaxy.

The corrected audit (3ef3850c, job 1772748) verified input hashes, buffers
and initial rank counts but rejected the CDM inventory. At coarse step 1
both AGN records report 49,944,374 CDM particles, mass 0.843376723521323
and 155,635,921 repeated references plus 4,425 invalid list accesses. The initial mass fraction was 0.843486669237231.
Job 1772751 independently found 49,953,121 particles before and after both
sink rebuilds, with matching aggregate fingerprints across each rebuild.
The second rebuilt mass was 0.8434866693186187. No exact global ID comparison
was made.

The active hierarchy diagnostic visits local active lists at every level.
After merge_tree_fine, fine heads may be stale and reception lists may hold
particles until virtual_tree_fine runs. A separate replay will test the live
base lists including reception grids. Keep the original failure visible.
