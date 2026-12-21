# Small-scale initial perturbations in the production G451 mesh

We compared the [single- and double-precision realizations](../g451_ic_precision_1802464/) inside all 2,015 parent cells in the G451 trace. Each parent contains 4,096 finest cells. We subtract each parent mean before measuring fluctuations. For relative velocities we subtract the two species in each precision before comparing the realizations. The denominator is the double-precision rms. Velocities are in km/s and density contrast is dimensionless. The slope regresses the single-precision fluctuations against the double-precision fluctuations.

| Quantity | Reference rms | Difference rms | Relative difference (%) | Slope |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM gas density contrast | 0.0755466 | 6.22375e-08 | 8.2383e-05 | 0.9999996 |
| ΛCDM gas velocity | 1.2801 | 0.00186467 | 0.14567 | 1.0000479 |
| ΛCDM CDM minus gas velocity | 0.067165 | 0.00271119 | 4.0366 | 0.9991763 |
| QUMOND gas density contrast | 1.25847e-06 | 3.95585e-11 | 0.0031434 | 0.9999964 |
| QUMOND gas velocity | 0.000873417 | 1.60313e-05 | 1.8355 | 1.0008517 |

The QUMOND gas velocity and the ΛCDM relative velocity are the most sensitive quantities. The signed fluctuations have slopes within 0.1 per cent of unity for both fields. Cellwise residuals are larger. In the QUMOND gas, the difference is about 0.016 m/s against a fluctuation of 0.87 m/s. These results support generation of the two larger initial-condition pairs with single-precision MUSIC. They do not establish convergence of halo formation or rotation curves. An evolved comparison will require the effect of the initial precision to be smaller than the signal being interpreted.

G487 runs first as the larger predicted memory load. Grammar jobs 1802632 and 1802633 generate the G487 and G503 initial conditions, respectively, with the second conditional on the first. They use one CPU, 476 and 450 GiB, and a 46-hour limit each. Projected permanent IC sizes are 188 and 241 GiB. Jobs 1802634 and 1802635 stage the corresponding compact hydro reader inputs after verification. No RAMSES dumps are scheduled in these four jobs.
