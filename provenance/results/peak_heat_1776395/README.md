# Heat input in the first L14 pilot step

Grammar 1776395 reads the baseline logs at cooling_varmax 4. All models end at a = 0.01000222816632185. Each column below uses the net heat input of its own model as the denominator.

| AMR level | LCDM 1776256 | QUMOND 1775939 | Newtonian gas 1775940 |
|---|---:|---:|---:|
| 8 | 99.980793% | 99.992540% | 99.992541% |
| 14 | 0.000734% | 0.000685% | 0.000685% |

The coarse mesh dominates the global increment. Compare level 14 separately in any tolerance replay. The finest mesh includes buffer cells. These shares do not measure the heating rate per unit mass in a selected galaxy.

The initial analysis 1776388 failed because the LCDM global inventory spans only the level 8 call. Log ordering verifies that the other six calls precede this bracket. The corrected analysis sums the committed changes reported by all seven levels. The LCDM heating source was positive in all 49,970,817 leaf updates. The level 8 inventory and the corresponding committed sum differ by 6.28e-8 of the latter, more than rounding of the printed inventory alone explains.

The two baryon-only logs bracket each call separately. Level 14 gains 9.05101e-22 and 9.04855e-22 in code units for QUMOND and Newtonian gas. Their difference exceeds the decimal display uncertainty. That bound excludes summation errors and integration errors. No physical detection follows. Different backgrounds have different elapsed proper times, and total gas energy includes kinetic energy.
