# G451 gas paths with an intermediate velocity measurement

The [earlier comparison](../g451_pathlines_1923758/) changed the
number of steps between two outputs. Here we instead change the number
of velocity measurements. We use z = 71.082 and 48.982 as endpoints
and either read the field at z = 58.832 or replace the field with a
linear interpolation between the endpoints in ln a. The intermediate
time lies 50.871% of the way through the interval in ln a. The
[calculation](../../tools/g451_path_cadence.py) uses identical
integration nodes and one Heun step on each side of the intermediate
time. The intermediate field supplies the velocity and divergence.
The density contrast enters only at the two endpoints. Neither path
is a particle trajectory measured independently of the fluid mesh.

## Result from Grammar job 1923788

Of 7,812,225 possible final positions, 6,955,650 admit both estimates
in both cosmologies. We define D as gas density divided by the cosmic
mean baryon density. The residual compares the change in ln D along a
path with the integrated convergence from the continuity equation.
The table gives the RMS residual divided by the RMS change for each
choice of velocity sampling.

| Diagnostic | ΛCDM | QUMOND |
| --- | ---: | ---: |
| Residual with two outputs | 26.21% | 13.35% |
| Residual with three outputs | 28.78% | 3.33% |
| RMS shift of inferred origin in level-12 cells | 0.0492 | 0.358 |
| Paths changing sign of the inferred change in ln D | 49,828 | 0 |
| Paths with a rise in physical density under either reconstruction | 0 | 0 |

In ΛCDM only 0.716% of the inferred density changes reverse sign
upon adding the intermediate output. The integrated convergence
changes sign at 342,037 sites, or 4.92%. The continuity residual
increases in ΛCDM even though the inferred origins shift by less
than in QUMOND in RMS. Sparse sampling alone cannot be assumed to
explain the residual. No numerical convergence claim follows.

The fixed location and the moving path indicate opposite signs for
2,041,372 ΛCDM sites under both choices of output times. Both
integrals support the reversal at 1,527,321 sites (21.96% of all
common positions). In QUMOND the relative density decreases in every
comparison. Both cosmologies show decreasing physical density even at
the path with the largest ratio of final to initial physical density.

These fractions refer to a longer interval than the preceding
two-output analysis. The two samples differ in their spatial coverage.
Job 1923793 uses z = 58.832, 48.982 and 39 with a dependency on the
verified z = 39 pair from job 1923299. The later interval includes a
change of hydrodynamic solver. No result from that job enters the table.

Run `sha256sum --strict -c artifacts.sha256` and
`python3 -IsB verify.py` for the compact results. Full inputs remain
in `/gpfs/kjhan/RAR_QUMOND/analysis/g451_path_cadence_1923788`.
