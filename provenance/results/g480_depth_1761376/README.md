# Group 480 adaptive depth and mass resolution

Grammar 1761376 at f8470d53 reads the first 51 complete coarse steps of 1760858. [prefix.txt](prefix.txt) gives the byte length through the last included main step line and the SHA-256 of that prefix. The [analysis](../../tools/g480_depth.py) checks the input manifest, effective configuration, contiguous fine-step numbering, positive time steps, separate counts in each mass bin and conserved total particle mass. The full solver checks remain pending until the parent completes. Job 1761377 independently checks all 64 steps against the completed evolution record if the parent succeeds.

Each [row](depth.csv) counts particles on mesh levels at or above the cut across the entire box. Different cuts overlap. Columns n8 through n11 are particle counts by initial mass level. In units of one L11 particle the weights are 512, 64, 8 and 1. The heavy fraction counts the first three bins by mass and is undefined for an empty selection. Fine steps and their logged code time increments refer to the whole coarse interval and are repeated across cuts. The top column describes occupied mesh levels at census time. A fine-step count is a workload indicator only, as the cell count and exchange cost vary.

At step 51 (a = 0.072152) the global census is

| Minimum mesh level | L10 particles | L11 particles | Heavy mass fraction |
|---|---:|---:|---:|
| 12 | 8811 | 1910105 | 3.559% |
| 13 | 1131 | 277496 | 3.158% |
| 14 | 200 | 57911 | 2.689% |
| 15 | 30 | 11839 | 1.987% |
| 16 | 0 | 264 | 0% |
| 17 | 0 | 0 | undefined |

L8 and L9 particles are absent from these selections. The census first reaches L12 at step 21 and L16 at step 42. Fine updates per coarse interval rise from 4 at step 1 to 128 at step 51. The L17 ceiling has yet to be populated in these censuses. Raising it cannot remove the heavy particles already counted on L12 through L15.

These counts give no spatial association with the final target. Require a centre and radius based census by initial particle mass around the descendant, including the innermost heavy particle distance, before interpreting a central rotation curve. A clean L16 subset alone cannot certify any halo radius.

Verify with `sha256sum -c artifacts.sha256`.
