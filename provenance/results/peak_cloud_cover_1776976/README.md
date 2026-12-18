# Cloud coverage on the L8 half-step mesh

Grammar 1776976 checked the positions from step 14 of the imposed
counterflow used in ../qumond_frozenwidth_1756430. The original cloud
side was 32 finest cells. All 107952 stellar particles and one sink
satisfied the coverage condition. Reducing the side to two finest
cells would violate it for 47971 stars and zero sinks. Covering those
positions requires at least 61102 oct splits, adding 427714 leaves
to the existing 31704. The count includes coarse-region stars.
It cannot estimate costs in a zoom with restricted stellar births.

For each particle, take all cells at the target level with positive
overlap, wrapping positions across the periodic boundary. Each missing
ancestor split is counted once across both species. This is a geometric
lower bound at one epoch. Mesh balance, ghost cells, future trajectories
and time evolution can add costs. The check does not change the mesh.
