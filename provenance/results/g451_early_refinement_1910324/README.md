# G451 refinement before the first stars

Grammar Slurm jobs 1804895 (ΛCDM, HLLC) and 1910324 (QUMOND, LLF with the sound-speed bound) are advancing towards the shared $z=39$ output. This check used their rank-zero logs on 2026-12-31 at 19:48 KST. The last shared snapshot was at $z=48.982113$.

The first printed ΛCDM mesh with level 13 followed step 839 at $z=46.056642$ and contained 27 level-13 octs. The most recent QUMOND observation with a mesh print was at step 668. The adjacent ΛCDM epochs bracket it in scale factor.

| Model | Completed step | Redshift | Highest occupied level | Octs at that level | Leaf cells | Stars | Sinks |
|---|---:|---:|---:|---:|---:|---:|---:|
| ΛCDM | 842 | 45.929762 | 13 | 27 | 52,586,430 | 0 | 0 |
| QUMOND | 668 | 45.895412 | 12 | 3,874,104 | 48,562,060 | 0 | 0 |
| ΛCDM | 843 | 45.887489 | 13 | 27 | 52,587,662 | 0 | 0 |

The inventories counted zero stars and zero sinks across the 176 sampled ΛCDM states and the 47 sampled QUMOND states. The latest audited ΛCDM state was step 947 at $z=41.697100$. Its inventory was available before the following mesh print.

The QUMOND count comes from `RAR_GLOBAL_INVENTORY_V1after_native_birth`, keyed to the completed step by adding one to the printed iteration. The ΛCDM count comes from `RAR_GLOBAL_INVENTORY_V1after_agn` at the start of the next update, before the new sink and star formation calls. The audit checked the completed update timing and agreement between the scale factors in the ΛCDM cooling and subsequent AGN inventories. It found no repeated or invalid particle-list entries in the selected inventories. Mesh counts come from the `Mesh structure` blocks labeled by the subsequent `Main step` line. A zero for mesh level in the extract marks an unavailable mesh print.

These are full-volume cell totals. Both decks allow level 20 and early, tagged gas refinement. Their mass refinement rules differ, and the two jobs use different hydro solvers. The $z=39$ pair will locate the refined cells relative to the tagged gas and any stars. A gravity-only attribution would require control of the refinement and hydro choices. The pending ΛCDM LLF control will test the effect of the hydro solver at the same output.
