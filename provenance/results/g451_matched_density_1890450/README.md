# Gas density on the same mesh in both G451 zooms

At redshift 58.832 the high resolution region contains gas above the cosmic
mean in 56.84 per cent of the sampled volume in ΛCDM. No sampled QUMOND
cell exceeds the mean. The QUMOND region already lay below the mean at
redshift 99. The initial perturbations, background expansion, gravitating
matter and force law all differ between the two runs.

## A common volume at fixed spatial resolution

Grammar job 1890450 read the [initial conditions](../g451_trace_ic_models_1802002/)
and [seven outputs](snapshots.txt). We reconstructed gas masses in the
2,015 original level 8 cells and checked each against the [earlier
measurement](../g451_region_history_1860287/parent_cells.csv.gz) or
the [fourth QUMOND output](../g451_pair_update_1880119/sample.csv.gz).
At redshift 58.832 six level 11 leaves in ΛCDM occupy part of one
parent cell (ID 12062538). We excluded the whole parent from every
comparison of fluctuations at every epoch. Each sample then contains
2,014 parents with 4,096 level 12 cells apiece, or 8,249,344 equal
volumes. No cell requires interpolation.

Each density is divided by the cosmic mean gas density in the
corresponding model. We averaged the level 12 values over successive
blocks of eight cells down to level 8. At each scale we split the
variance about the regional mean into the variance of the 2,014
parent means and the mean variance within a parent. The two terms
sum to the total variance. The table gives the finest measurements.
The [complete results](matched.json) include all five smoothing scales.

| Redshift | ΛCDM rms | QUMOND rms | Within parents, ΛCDM (% of variance) | Within parents, QUMOND (% of variance) |
| ---: | ---: | ---: | ---: | ---: |
| 99 | 0.09298 | 1.768e-5 | 66.01 | 0.507 |
| 84.471 | 0.09978 | 3.109e-5 | 55.99 | 0.551 |
| 71.082 | 0.11509 | 7.804e-5 | 49.75 | 0.624 |
| 58.832 | 0.13664 | 1.952e-4 | 44.32 | 0.698 |
| 48.982 | pending | 4.220e-4 | pending | 0.764 |

The QUMOND fluctuations grow even as the region loses gas. At
redshift 58.832, averaging over each entire parent leaves an rms of
1.945e-4 in QUMOND and 0.10196 in ΛCDM. The finest resolved cells
span 151 proper pc and a parent spans about 2.42 proper kpc at
that epoch. Spatial smoothing measures the distribution of variance
in an existing run. Demonstrating convergence requires simulations
with different resolutions. The same comoving cells need not contain
the same gas at later times.

## Gas mass and star formation

For the mass cut we used all 2,015 parents. Both [the composite
gas criterion](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/flag_utils.kjhan.f90#L1026-L1050)
and the [gas criterion during the cooling restriction](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/flag_utils.kjhan.f90#L545-L549)
use a reference mass from the run. The level 12 gas threshold
of eight reference masses corresponds to eight times the cosmic
mean in both runs. No level 12 cell in the selected volume reaches
the threshold at any output. At redshift 58.832 the maxima reach
24.04 per cent of the threshold in ΛCDM and 12.48 per cent in QUMOND.
Particle contributions to refinement in ΛCDM and mesh buffering
are outside the scope of this gas mass comparison.

The [star formation threshold](../g451_sf_coverage_1884299/) is
200 times the mean at these epochs. Removing the minimum birth
level alone would still yield no eligible cells. The calculation
cannot determine how the gas would have evolved with finer initial
resolution or a different refinement criterion. Neither the initial
volume nor the individual cells provide independent galaxy samples.

The original job ran with one CPU for 126 seconds. The [code](https://github.com/kjhan0606/LagRamses/blob/8c8af019d942e3348419af4e6ae3c6de30856fd6/provenance/tools/g451_matched_density.py)
and [batch script](job.sbatch) produce no new snapshots. Run
`sha256sum -c artifacts.sha256` to check the compact measurements.
Input and source manifests refer to the original Grammar files.
