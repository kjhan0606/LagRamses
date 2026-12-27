# Star formation in the first three pairs of Group 451 outputs

Neither model formed a star particle by redshift 58.832. We tested
the gas in each leaf cell with a tracer mass fraction above 0.5,
including the buffer around the [initial volume](../g451_region_history_1860287/).
All tagged cells met the temperature criterion. No tagged cell
reached either the density threshold or the required refinement
level. The counts describe the gas at the saved epochs. The
cumulative birth counters independently record zero births.

## Density and spatial resolution

Both CPU builds use the [same stellar prescription](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/star_formation.kjhan.f90#L176-L189).
The code converts gas mass density to hydrogen number density
using X = 0.76 and a particle mass of 1.660539 × 10⁻²⁴ g.
Star formation requires a density above the larger of 1 cm⁻³
and 200 times the cosmic mean hydrogen number density. The latter
sets the threshold at all three epochs. The temperature divided
by the mean molecular weight must be at most 20,000 K.

| Redshift | Peak in ΛCDM (cm⁻³) | Peak in QUMOND (cm⁻³) | Threshold (cm⁻³) | Finest tagged level | Required level |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 84.471 | 0.19527 | 0.12016 | 24.037 | 12 | 20 |
| 71.082 | 0.12611 | 0.07205 | 14.418 | 12 | 20 |
| 58.832 | 0.07930 | 0.04119 | 8.246 | 12 | 20 |

The [earlier peak search](../g451_region_history_1860287/) used
the advected hydrogen density and a particle mass of 1.66 × 10⁻²⁴ g.
The analysis reproduced all six earlier peaks before comparing
the star formation thresholds. The [measurements](conditions.json)
give both densities and the numbers passing each cut separately.

## Mass of a single event

The checkpoint header gives the initial gas mass per level 12
cell at the mean density. One event converts 10 per cent of
the initial mass, or 459.7 solar masses, into stars. The
[sampling routine](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/star_formation.kjhan.f90#L1019-L1031)
allows conversion of at most half the gas in a cell. With zero
mass loading at birth, one event requires at least 919.4 solar
masses of gas in an eligible cell.

At redshift 58.832 the finest tagged cells span 151.2 proper pc.
Every tagged cell contains enough mass at the current resolution.
The [birth rule](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/amr_parameters.jaehyun.f90#L933-L943)
allows star formation only at level 20 in the two zooms. A cell at
level 20 would span 0.5905 proper pc at the same epoch. Packing
919.4 solar masses of gas into the smaller cell would require a
hydrogen density of 1.383 × 10⁵ cm⁻³. The mass constraint depends
on cell volume and redshift. No cell reached level 20. The calculation
cannot predict the redshift of the first star or distinguish the
two gravity laws from the absence of stars.

## Reproduction

Grammar job 1860574 ran the [analysis](../../tools/g451_birth_conditions.py)
at revision 41377ed7076441b99f2dc0ea3d7118ae32f515f5 on one CPU.
The [job](job.sbatch) checked the hashes of the six original
checkpoints and the [executables and input files](decks.sha256).
The reader reconstructed the non-virial cuts from the gas
variables and header units. The reader also checked the counts
at each level against the earlier measurements and compared
the minimum cell mass in code and physical units. No simulation
or additional snapshot was needed.
