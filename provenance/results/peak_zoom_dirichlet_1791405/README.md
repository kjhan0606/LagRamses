# Early peculiar gravity at l_PP

Grammar 1791405 ran 15f8df64 at a = 0.01007596192292711. Each
cell spans 91.13 proper pc. Job 1791411 awaits the step 160 density
analysis 1790704. [The other site](../peak_zoom_dirichlet_1791406/)
uses the same operators and radii.

At radius 16 cells (1.458 proper kpc), the inward accelerations are
in m/s². The last two columns give the signed projection of the
harmonic term onto the centred acceleration in the ball.

| Model | Gas alone | Total | 96³ | 128³ |
|---|---:|---:|---:|---:|
| Newtonian gas | 3.8313e−15 | 3.8313e−15 | 0.6770 | 0.6770 |
| QUMOND | 3.8325e−15 | 3.3099e−14 | 0.6266 | 0.6266 |
| ΛCDM | 2.6755e−13 | 3.0070e−12 | 0.1182 | 0.1070 |

The QUMOND inward acceleration is 8.64 times its gas prediction.
The ΛCDM gas alone gives about 70 times the QUMOND gas value.
Comparing the total fields therefore mixes the gravity law with
large differences in baryon clustering. Both regions predate discs.

In the larger cube the relative L2 residual of the Newtonian source
against the gas prediction is 2.27e−7. The relative errors in the
centred native acceleration are below 6e−12 using second order for
the two gas runs and fourth order for ΛCDM. Using second order for
ΛCDM gives 0.00380. All values are in summary.json. Run
`sha256sum --strict -c artifacts.sha256` to verify the archive.

## Measurement

We use the same L14 cells at the registered initial position for all
three runs. The cubes have 96 or 128 cells per side. We subtract
the mean acceleration vector separately in each ball. All projections
are signed dot products with the total centred vector field divided by
its squared norm. They sum to unity, but they are not variance fractions.

In mesh units the potential is scaled by the acceleration unit divided
by the code cell width. Its seven-point Laplacian is the effective
source. A sine transform solves the discrete Poisson equation for this
source with a zero potential on the outer layer. Subtracting this
solution from the measured potential leaves a discrete harmonic field
that carries the measured boundary values. A second solve uses only
the gas contrast with coefficient 1.5 a Ωb times the code cell width
and the acceleration unit. Both use the same boundary convention.
The code checks the split against an analytic tide and a random field
with a known interior potential.

The common acceleration uses a second-order centred gradient. We also
compare second- and fourth-order gradients against each native field.
The inward acceleration is the sum of the effective source over cell
centres inside the sphere divided by the area of a sphere with the
same volume as those cells. Positive denotes inward peculiar gravity.
This discrete flux cancels a harmonic field. It does not measure the
speed of a circular orbit. At fixed radius the total and the flux must
agree across nested cubes by construction. Only the split between
interior and boundary contributions is sensitive to the cube size.

A harmonic contribution can carry real tides as well as boundary
errors. The inferred source includes any numerical residual or time
offset. It is not an independent measurement of dark matter or a new
solution of the QUMOND equations. The Newtonian gas run checks how
well the measured source follows the instantaneous gas density.
The ΛCDM and QUMOND runs have different initial gas fields and
expansion histories.
