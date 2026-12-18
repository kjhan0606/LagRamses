# Illustrative speed precision for NGC 1672

Grammar job 1777377 used the fixed-source predictions from
[the three-radius calculation](../ngc1672_continuous_1777350/summary.json).
For each geometry and each of five gas prescriptions, its conservative
contrast gap includes the continuous NFW mass and concentration interval.
The QUMOND and NFW comparison for each row uses the same gas prescription.
No observed velocities were opened.

For C = w . log10(g), with g = V²/R, the derivative with respect to the
three measured speeds is 2 w_i / (ln(10) V_i). The table gives the largest
common standard deviation per speed such that three times the linearized
standard deviation of C does not exceed the smallest model gap among the
five cases. The three-speed covariance is sigma² rho^|i-j|. Values are
km/s and use QUMOND equivalent speeds to evaluate the derivative.

| Geometry | Independent, rho=0 | rho=0.5 | rho=0.9 |
| --- | ---: | ---: | ---: |
| PHANGS | 0.263 | 0.408 | 0.996 |
| H I | 0.215 | 0.333 | 0.809 |
| Infrared | 0.124 | 0.193 | 0.470 |

The positive correlations suppress part of this difference statistic and
raise the illustrative threshold. A physical beam need not produce this
covariance. The calculation excludes bias, beam smearing of the signal,
noncircular gas motion, inclination, distance, mass-to-light uncertainty,
external field, and alternative halo shapes. It also does not cover the
case in which the two models use different gas prescriptions. It is a
planning calculation, not a detection or an estimate of actual data errors.
The finite-difference propagation assumes the speed errors are small.
The preceding 384-grid predictions need the pending box and resolution
checks before quantitative observational interpretation.
