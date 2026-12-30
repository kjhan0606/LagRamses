# How the initial gas density selects the direction of mass change in G451

The G451 footprint gains gas in ΛCDM and loses gas in QUMOND between redshifts 99 and 58.832. The same signs occur in 17.6 per cent of the comparison volumes across the box. They occur in 6,065 of the 6,077 volumes whose initial gas density in each model resembles that of G451. When we select the opposite initial contrasts, all 7,609 volumes instead lose gas in ΛCDM and gain it in QUMOND. The choice of an initial region matters when interpreting the sign of the gas response.

[Figure](../g451_translation_plot_1898961/initial_density.pdf) · [Growth at the target and matched positions](../g451_translation_plot_1898961/target.csv) · [Joint counts](../g451_translation_plot_1898961/paired.csv) · [Full measurements](selection.json)

## Which positions resemble G451?

The 2,015 [parent cells](../g451_region_history_1860287/) have a single fixed shape in comoving coordinates. Each cell spans 25/256 comoving Mpc/h. We shifted the entire shape by every integer displacement in the periodic box. We excluded all placements touching the initial level-9 grid rectangle padded by one base cell in every direction. The padding covers the stencil used to estimate transport. This left 16,534,132 out of 16,777,216 translations. No evolved quantity enters the matching criteria.

The [analysis](../../tools/g451_translation.py) measures the density contrast δ of the gas averaged inside each footprint at redshift 99. The flow estimate is the negative average divergence of (1 + δ_cell) times the peculiar velocity, divided by H and by 1 + δ. Centred differences use the proper base cell width at redshift 99 and the gas velocity in km/s. The result estimates d ln M / d ln a at that position. The moving gas can cross the boundaries of these fixed volumes.

For each variable we require the difference from G451 to be at most 0.05 times its spatial standard deviation in the comparison sample of that model. The reflected sample matches the negative of each target density contrast. It uses the actual fields at other locations. We made no change to the initial conditions. The target was already known when we chose these intervals, so this analysis is exploratory.

| Model | Initial δ | Initial density percentile | Change in G451 gas mass | Median at matched density | 10th to 90th percentiles |
| --- | ---: | ---: | ---: | ---: | ---: |
| ΛCDM | +0.015674 | 73.93 | +1.378% | +1.287% | +0.956% to +1.562% |
| QUMOND | −0.000192 | 11.90 | −0.183% | −0.212% | −0.320% to −0.175% |

The table matches each model separately. The figure groups positions in density bins of width 0.2 standard deviations. It shows the median at three redshifts and the 10th to 90th percentiles at the last shared output. Each panel uses its own vertical range. The standard deviation of the initial contrast over translations is 0.02432 in ΛCDM and 0.0001595 in QUMOND.

## Agreement at common coordinates

Here we apply the criteria simultaneously in both models at each translated position. A plus sign indicates an increase in gas mass since redshift 99. The columns count positions at redshift 58.832.

| Selection | All positions | ΛCDM + and QUMOND − | ΛCDM − and QUMOND + | Both + | Both − |
| --- | ---: | ---: | ---: | ---: | ---: |
| Outside the padded rectangle | 16,534,132 | 2,909,695 | 3,385,265 | 5,016,969 | 5,222,203 |
| Initial density | 6,077 | 6,065 | 0 | 0 | 12 |
| Initial density and flow | 3,439 | 3,439 | 0 | 0 | 0 |
| Opposite initial contrasts | 7,609 | 0 | 7,609 | 0 | 0 |

At redshifts 84.471, 71.082 and 58.832 the respective numbers of density matches with the G451 signs were 6,077, 6,074 and 6,065. At the last epoch the narrower density interval of 0.01 standard deviations gives 227 of 227, and the wider interval of 0.10 gives 24,867 of 24,914. Matching on flow as well as density includes a local predictor of the direction of mass transport. This conditioning cannot establish that the subsequent dynamical evolution is independent of gravity.

## Checks and interpretation

We used level-8 initial gas fields for the comparison placements and initial flow estimates. For G451 we measured the initial gas mass from its level-12 cells. The two estimates of the target mean density differ by at most 7.2 × 10⁻¹² in units of the mean baryon density. At each output the calculation adds the mass of every leaf to its level-8 ancestor and checks that the volume of each parent is fully accounted for. All six outputs reproduce the saved masses in each of the 2,015 parent cells. The tests compare periodic correlations to explicit sums and check the flux sign and selection rules.

The [direct calculation](../../tools/g451_disjoint.py) independently summed the final leaf masses and the initial grid values within every density match. It recovered all the sign counts above at the primary width. To limit overlap we then visited positions in order of increasing Euclidean distance in the standardized initial variables. We skipped a position if any of its 2,015 cells had already entered the sample. We repeated this selection separately for each criterion. The resulting [list of displacements](../g451_disjoint_1898968/disjoint.csv) depends on the order of selection. It provides one disjoint subset per criterion. More than one such subset is possible.

| Initial selection | Disjoint placements | Median mass change in ΛCDM | Median mass change in QUMOND | Signs of all placements |
| --- | ---: | ---: | ---: | --- |
| Density | 73 | +1.233% | −0.205% | ΛCDM + and QUMOND − |
| Density and flow | 61 | +1.344% | −0.204% | ΛCDM + and QUMOND − |
| Opposite density contrasts | 78 | −1.445% | +0.208% | ΛCDM − and QUMOND + |

The [direct check](../g451_disjoint_1898968/disjoint.json) found that the three sets of comparison positions used only unrefined cells at the final epoch. The target underwent finer evolution. All positions share long waves in one box. Even disjoint volumes cannot provide independent galaxy counts. These measurements describe gas at fixed coordinates. They cannot identify bound descendants, establish convergence, or measure a rotation curve. The two cosmologies differ in matter content, expansion history, initial perturbations and the law of gravity.

## Reproduction and pending control

Grammar jobs 1898949, 1898961 and 1898968 [completed](slurm.psv) without advancing either model or writing dumps. The [submission records](commands.psv) contain the source revisions. Use `sha256sum --strict -c grammar.sha256 followup.sha256` here and `sha256sum --strict -c grammar.sha256` in the plot and disjoint directories. In the JSON and conditional CSV, mass changes are fractions of the initial mass. The target table gives percentages. The paired table counts signs.

[Job 1898963](followup.psv) depends on 1892430, which checks the [Newtonian baryon control](../g451_fixed_1891706/) against the QUMOND run with the same gas, background, clock and executable. At step 160 it will measure the paired difference in gas growth at fixed initial density, including positions away from the ΛCDM target. It requires no stellar or black hole history. The two runs differ in the gravity switch and the inactive sink insertion option. The comparison stops if either contains particles. The results above use only the ΛCDM and QUMOND zooms.
