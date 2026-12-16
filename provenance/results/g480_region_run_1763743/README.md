# Regional thermal state after four Group 480 expansion steps

Grammar 1763743 at 65b7d5a6 finished in 12 min 48 s with the [instrumented solver](../g480_region_1763735/README.md). The effective file /gpfs/kjhan/RAR_QUMOND/runs/g480_region_run_1763743/zoom/effective.nml matched preflight 1763739. The four-step replay preserved the reported main energy history, expansion factors and leaf counts of the corresponding steps in the [pressure run](../g480_pfix_run_1763411/README.md). No snapshots or backups were written.

The [regional measurements](zoom/region.csv) use synchronized leaves after cooling. Temperatures are mass-weighted T/μ in K. The standard deviation measures variation among cells. It does not estimate uncertainty in the mean.

| Epoch | Marked mean | Marked standard deviation | Outside mean | Box mean | Continuous tracer mean |
|---|---:|---:|---:|---:|---:|
| 1 | 115.414 | 7.933 | 119.252 | 119.247 | 115.416 |
| 2 | 99.724 | 15.420 | 107.893 | 107.881 | 99.726 |
| 3 | 85.930 | 22.627 | 100.143 | 100.123 | 85.928 |
| 4 | 74.434 | 29.365 | 96.507 | 96.476 | 74.438 |

The marked gas carries approximately 0.138 percent of the gas mass. Using the continuous tracer weight in place of the half-density threshold shifts the mean by less than 0.005 K at every epoch. The summed internal energy agrees with the independent reconstruction from pressure and cooling records to within 4 × 10⁻¹⁴ in relative terms. Both diagnostics read the same physical calculation.

The [whole-box step sensitivity](../g480_budget_1763767/README.md) weights gas outside this selection most heavily. The marked gas and the box at one step size have different means. That difference is not a time integration error estimate. Compare the same selections at the shorter steps before inferring temporal convergence. These measurements precede galaxy formation.

Verify retained files with `sha256sum -c --ignore-missing artifacts.sha256 inputs.sha256`.
