# DDO 133 response through 120 Myr

Grammar 1754160 ran 6222a92 on the six [corrected 30 Myr configurations](../ddo133_tracer_1754110/README.md). All earlier complex coefficients and signed tangent estimates were reproduced to 1e-10 km/s. We retained the 88–186 and 76–198 arcsec annuli. The additional 64–210 arcsec test failed the Courant check in 1754132 and still failed at 90.217 Myr in 1754144 with ten levels of step bisection. The failed extension is excluded. The completed six cases cannot establish independence from the radial boundaries.

| Time (Myr) | Contrast | Nonlinear shift | Shift / tangent | Boundary change | Gravity grid change |
|---|---:|---:|---:|---:|---:|
| 30 | 1.580 | 0.039 | 2.47% | 0.001 | 0.050 |
| 50 | 2.320 | 0.162 | 6.82% | 0.083 | 0.057 |
| 80 | 2.708 | 0.236 | 8.31% | 0.308 | 0.056 |
| 120 | 2.409 | 0.310 | 11.55% | 0.702 | 0.062 |

All velocities are norms in km/s of complex third harmonics across six rings. The contrast is QUMOND minus DC14. The nonlinear shift is its difference from the response extrapolated from ±1% forcing at the same time. Both use a 62.5 pc gravity grid and 0.5 arcsec radial sampling with 256 azimuths. Boundary and gravity changes measure the norm of a vector difference at 1 arcsec sampling and 128 azimuths. They compare the two annuli and the 125 versus 62.5 pc gravity grids, respectively. The gas grid test changes both radial and azimuthal sampling. None of these changes is a statistical uncertainty.

At 50 Myr the boundary change first exceeds both grid changes at the sampled times. At 120 Myr it is still 0.314 km/s when restricted to the inner four of the six measured rings. Treat the late response as a boundary sensitivity experiment. These intrinsic transient harmonics do not measure an observed galaxy preference or guarantee a stationary gas response.

[All comparisons](products/sensitivity.csv) · [Time series](products/summary.csv) · [Conservation](products/audit.csv) · [Finer gravity test design](../ddo133_gravity_check_1754150/README.md)

No step bisection was needed in the six completed configurations. The largest relative mass and torque-corrected angular momentum residuals were 1.17e-17 and 2.10e-17. The minimum density relative to the initial profile was 0.0925.

[Figure](../plot_ddo133_transient_1754187/transient.pdf) · [Plot diagnostics](../plot_ddo133_transient_1754187/analysis.log)
