# Heat input per volume in the L14 pilots

Grammar 1776430 used the mesh before the first thermal update at a = 0.01000222816632185. Job 1776421 had read the final mesh, and the LCDM check against the number of updated leaves failed. LCDM refines again after this update. At level k the number of leaves is eight times the number of octs minus the number of octs at k+1. The resulting volumes sum to one. The LCDM counts match the source log at each level. The two baryon-only runs have fixed leaf counts during this step.

| Model | L14 leaves | Fraction of box volume | Heat per volume / box mean |
|---|---:|---:|---:|
| LCDM | 31,772,728 | 7.22428e-6 | 1.01624 |
| QUMOND | 30,114,000 | 6.84713e-6 | 1.00090 |
| Newtonian gas | 30,114,000 | 6.84713e-6 | 1.00063 |

The small fraction of total heating in L14 largely reflects its small volume. The QUMOND increment exceeds the Newtonian gas increment on L14 by 0.02719%. Their difference of 2.46e-25 in code units exceeds the display bound of 2e-27. This bound covers decimal printing only. Summation, integration and spatial errors remain. LCDM and QUMOND cover different volumes and elapsed proper times. The rates in summary.json use the mean gas density of each box and the table durations in times.json. They are not rates per unit gas mass within a galaxy. These data do not establish a late-time RAR signal.
