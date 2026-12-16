# Cost of evolving the Group 434 QUMOND zoom

The Group 434 baryon-only setup starts at redshift 99. The lagRamses
clock advances in the dimensionless supercomoving time
\(\tau=H_0\int dt/a^2\). For the prescribed flat baryon and cosmological
constant background, the increment is

\[
\Delta\tau =
\int_{a_1}^{a_2}
\frac{da}{\sqrt{0.0493017\,a^3+0.9506983\,a^6}}.
\]

The integral from redshift 99 to the present is approximately 76.84642.
The run logs give the initial clock as -76.8464181 with zero at the
present. Numerical quadrature of the prescribed background gives the
following estimates. Step counts round the clock interval divided by
the stated cap upwards.

| Target redshift | Clock interval from redshift 99 | Steps at cap 0.01 | Steps at cap 0.085 |
| --- | ---: | ---: | ---: |
| 49 | 26.38123 | 2639 | 311 |
| 28 | 41.56397 | 4157 | 489 |
| 10 | 60.15688 | 6016 | 708 |
| 3 | 71.56467 | 7157 | 842 |
| 0 | 76.84642 | 7685 | 905 |

The caps give the minimum number of steps for each fixed cap in the
continuous clock. The actual integrator also limits the step by the
hydrodynamic, gravitational, and particle criteria. The existing
[first restart](results/qumond_g434_sources_1763643/README.md) used
16 ranks and took 1726 seconds, including startup and one step. Repeated
steps may reuse the field at the preceding endpoint. As a reference
cost only, assigning the entire measured replay time to each step at
cap 0.085 would give approximately 6.2 days to redshift 49 and 18.1 days
to the present. Those times exclude queuing and apply no corrections for
changing refinement, physics, solver iterations, or reuse of the
preceding field. They are neither lower nor upper bounds for runtime.

Gravity is counted in multiple legacy timers. Most of the reference
time falls in the Poisson and particle categories. The particle
category includes the new gravity solve in
`qumond_evolution_end`; the legacy particle total cannot measure
time spent on stars or black holes. The matched MPI FFT replay can
compare elapsed time for the two implementations on one node.
The matched time-step runs can compare cap 0.085 with two steps of
0.0425 at a common endpoint near redshift 99. Choosing a cap for later
epochs requires measuring timestep sensitivity as the gas collapses.
