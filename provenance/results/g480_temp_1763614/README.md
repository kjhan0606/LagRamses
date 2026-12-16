# Thermal sensitivity to the expansion step in Group 480

Grammar 1763614 at 5aed195e reproduces [the original series](../g480_temp_1763613/base.csv) byte for byte. For both the original twelve steps and [the shorter eight steps](../g480_half_1763541/README.md) the sum reconstructed from terminal leaf updates matches the printed internal energy to the three significant digits available. The four matched pairs cover the early part of the original evolution only.

| Epoch | Original mean T/μ (K) | Shorter mean T/μ (K) | Relative change |
|---|---:|---:|---:|
| 1 | 119.25 | 117.07 | −1.83% |
| 2 | 107.88 | 103.23 | −4.31% |
| 3 | 100.12 | 91.75 | −8.36% |
| 4 | 96.48 | 83.29 | −13.67% |

The [table](pairs.csv) gives the pressure contribution of the last synchronized visits only. At the fourth epoch the ratio of these corrections to internal energy falls from 7.60 percent to 1.22 percent. The change in the mean incorporates the preceding evolution, including transport and heating and cooling. Neither calculation measures a disc temperature. The size of the discrepancy cautions against interpreting the original thermal trajectory as converged.

The [third step size](../g480_quarter_1763623/README.md) is running under 1763624. Job 1763628 will compare signed successive changes in the mean and the integrated pressure work separately. Verify with `sha256sum -c artifacts.sha256`.
