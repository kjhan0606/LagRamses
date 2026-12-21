# Does the advected zoom tag select the initial angular momentum of the traced gas?

At redshift 99 we computed the mass-weighted specific angular momentum separately for the gas in the traced parent cells and for all gas marked by the refinement mask. Both measurements subtract the respective gas centre of mass and bulk peculiar velocity. Positions are proper kpc and velocities are km/s. Each marked patch lies in a contiguous translated region smaller than half the periodic box width. We verified the mass and cell count of each selection against the [archived gas inventories](../zoom_trace_gas_mass_1803860/) and recovered all six [previously measured angular momentum vectors](../zoom_initial_gas_spin_1804517/) within the traced cells.

| Region | Mask | ΛCDM magnitude ratio | ΛCDM angle | QUMOND magnitude ratio | QUMOND angle |
| --- | --- | ---: | ---: | ---: | ---: |
| 434 | Original | 3.704 | 113.13° | 2.552 | 69.79° |
| 451 | Original | 1.878 | 133.68° | 1.605 | 10.26° |
| 451 | Compact | 1.099 | 2.13° | 1.090 | 0.55° |
| 470 | Original | 1.192 | 39.40° | 1.723 | 2.95° |

The numerator is the magnitude in all marked gas and the denominator is the magnitude in the traced gas. Each angle compares the two selections within a single model. In the ΛCDM initial conditions of Groups 434 and 451 the two angular momentum vectors have a negative dot product. For Group 451 the same input density and velocities on the same lattice permit a controlled change of the marked volume. The compact mask increases the traced mass fraction from 27.1% to 82.0% in ΛCDM and from 26.7% to 81.5% in the baryon-only run. It also brings the directions closer in both models. A single tracer for the padded mask cannot determine the subsequent angular momentum of material drawn only from the traced parent cells. A fixed spatial aperture measures gas currently at those coordinates.

Grammar job 1804538 read the existing initial conditions and wrote no snapshots. The G451 matched-epoch production jobs use the original mask. Neither initial direction identifies a stellar disc.
