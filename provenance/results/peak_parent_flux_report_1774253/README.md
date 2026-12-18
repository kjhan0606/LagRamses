# Failure of the second-order transport update at step 311

The isolated Grammar replay 1774252 stopped on the expected nonpositive
internal energy. Grammar 1774253 matched the before and after kick events
to 1773676, and reconstructed the actual transport update from fluxes for
all 13 logged steps. The 325 trials used copies of the same input stencils.
Only the original fluxes entered the simulation. JSON step 310 refers to
the update from completed step 310 to step 311.

The final trial begins with internal energy density 5.99947e−15. The
table gives the internal energy density after transport in code units.

| Scheme | dt = 0.085 | dt/2 | dt/16 |
| --- | ---: | ---: | ---: |
| HLLC, monotonized central | −5.233e−14 | −2.288e−14 | 2.421e−15 |
| HLLC, minmod | −3.743e−14 | −1.550e−14 | 3.336e−15 |
| HLLC, zero slopes | 8.265e−15 | 7.128e−15 | 6.140e−15 |
| LLF, zero slopes | 1.727e−14 | 1.160e−14 | 6.696e−15 |
| HLLC, monotonized central without predictor gravity | −5.116e−14 | −2.259e−14 | 2.425e−15 |

[Grammar 1774282](../peak_parent_flux_axes_1774282/axes.tsv) verified
the directional energy accounting for all 325 trials, using the exact
product rule from 1774278. At the original step, x, y, z contribute
−3.151e−14, −2.217e−15 and −2.460e−14 respectively. The small residual
in the discrete product rule is below 1e−26 at this event.

The negative update survives removal of the predictor force alone.
The two zero-slope trials yield positive energy at all sampled time
fractions for this event. Minmod at half step fails when applied only
to this stencil. Job 1774530 instead starts with minmod at z = 99.
These local trials do not test neighbouring cells or justify a floor.
A change to numerical fluxes would have to update shared faces
consistently and pass conservation checks across rank and AMR boundaries.
