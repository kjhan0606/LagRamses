# CDM sampling and the change in estimated gravitational energy

Grammar 1781918 used build 1781639 with two isolated test objects.
The input script at aa8c6e81 resamples the same periodic GRAFIC
displacements and velocities at cell centres on finer particle lattices.
The 8³ case follows the original reader. The other cases preserve
total dark mass and add no new Fourier modes. The gas IC, cooling,
timestep limit, Poisson solver and disc selection are unchanged.
Attempt 1781893 stopped when parsing a multiline build command before
any simulation. No snapshots or backups were produced.

Grammar 1781946 checked that all runs used identical leaf coordinates
and epochs. Summing squared force on leaves with volume weights and
dividing by −3 Ωm a reproduces logged epot within 0.5% at all four
steps. The table gives the second step when L5 first appears. Force
differences are the volume-weighted L2 norm of the vector difference
divided by that of the 128³ run in the same region.

| Particles | econs | All leaves | L5 only |
|---:|---:|---:|---:|
| 512 | −0.346 | 75.93% | 276.43% |
| 4,096 | −0.00884 | 11.44% | 23.18% |
| 32,768 | −0.0334 | 3.87% | 6.04% |
| 262,144 | −0.0352 | 1.08% | 1.76% |
| 2,097,152 | −0.0357 | reference | reference |

The largest field discrepancy occurs when the mean particle spacing
is four times the L5 cell width. The much smaller econs at 16³ would
give a misleading impression of accuracy. At 128³ the magnitude of
epot still increases from 8.715e−7 to 9.106e−7 between the first and
second steps. Changing particle sampling explains much of the original
jump but leaves a residual associated with opening new mesh levels.
A smooth-source comparison at fixed epoch is needed to identify the
remaining contribution. This test does not measure physical energy loss.

The reference has 64 particles per L5 cell on average before displacement.
It has finite mesh and particle errors. Its particle count describes a
whole 16 Mpc periodic box near z=49, with a synthetic perturbation.
It cannot establish the required particle count for an evolved galaxy
or convergence of any particular rotation curve.
