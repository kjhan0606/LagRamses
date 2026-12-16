# Three expansion intervals for the whole-box temperature

Grammar 1763628 at 4aa09a13 compared the [reference](../g480_pfix_run_1763411/README.md), [half](../g480_half_1763541/README.md) and [quarter](../g480_quarter_1763624/README.md) intervals. The method reconstructs synchronized internal energies at matched scale factors from the last leaf visits on each level. Each reconstructed sum agrees with the printed energy to its reported precision. The [comparison](comparison.csv) also separates the gross pressure correction accumulated during each interval.

| Epoch | Reference T/μ (K) | Half (K) | Quarter (K) | Absolute ratio of successive differences |
|---|---:|---:|---:|---:|
| 1 | 119.247 | 117.070 | 116.088 | 0.451 |
| 2 | 107.881 | 103.234 | 101.604 | 0.351 |
| 3 | 100.123 | 91.753 | 89.321 | 0.291 |
| 4 | 96.476 | 83.292 | 79.310 | 0.302 |

All differences shrink with the same sign. At epoch four a 3.983 K change remains, about 4.8 percent of the half-step value. The interval pressure correction falls from 5.746 × 10⁵⁶ to 1.304 × 10⁵⁶ to 9.592 × 10⁵⁴ erg. This rapid fall does not ensure thermal accuracy. [Regional tests](../g480_region_1763735/README.md) compare both mean and dispersion in the marked gas before proceeding to late times.

Verify with `sha256sum -c artifacts.sha256`.
