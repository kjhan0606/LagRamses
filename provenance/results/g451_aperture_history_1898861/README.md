# Gas growth in fixed comoving volumes in G451

Grammar job 1898861 read the two gas initial conditions at redshift 99 and seven [production snapshots](snapshots.txt). Job 1898881 made the [figure](../g451_aperture_plot_1898881/growth.pdf) and two tables. Both jobs [completed](slurm.psv) without evolving the gas or writing a checkpoint. The paired series ends at redshift 58.832. The QUMOND output at 48.982 is stored separately for the next comparison.

## Where gas accumulated

The [analysis](../../tools/g451_aperture_history.py) places a sphere at each of the 2,015 [parent cell centres](parent_cells.csv.gz) that trace the ΛCDM target. Each radius spans 0.08075453 comoving Mpc/h, or 2 proper kpc at redshift 58.832. The calculation uses the same 9,808 level-12 cell centres within each sphere at every epoch. It combines finer leaves by volume and excludes a measurement when any cell lacks full coverage. Two parent IDs, 11609546 and 12062538, fail this requirement in the paired series. The remaining 2,013 spheres overlap in one region. They cannot serve as independent galaxies.

| Model | Centres gaining gas since redshift 99 | 10th percentile | Median change | 90th percentile |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM | 1,196 | −5.129% | +1.059% | +7.252% |
| QUMOND | 0 | −0.208% | −0.182% | −0.161% |

The [growth table](../g451_aperture_plot_1898881/growth.csv) also follows the two density peaks selected at redshift 58.832 in the [earlier comparison](../g451_resolution_1898796/). Fixing the coordinates of the ΛCDM peak gives a gas mass change of +20.038% in ΛCDM and −0.176% in QUMOND. At the QUMOND peak the corresponding changes are −0.245% and −0.145%. Both peak locations depend on an evolved field. The 4 kpc check at the QUMOND peak lacks full resolution and has no value in [the peak table](centres.csv).

## Initial conditions and subsequent changes

Each sphere has a fixed comoving volume. Its gas mass changes in proportion to its density divided by the cosmic mean gas density of the same model. We average this ratio with equal weight per centre. The [ΛCDM minus QUMOND difference](../g451_aperture_plot_1898881/difference.csv) was 0.015861 at redshift 99. It rose by 0.015793 to 0.031654 at redshift 58.832. Thus about half the final offset was present initially. The models also differ in their expansion history, gas velocities and dark matter content. Only the [separate gas experiment](../g451_fixed_1891706/) holds the input fields and background fixed when changing the law of gravity.

## Check with the velocity field

For an independent check we use a smooth weight proportional to (1 − r²/R²)³ inside the same radius, normalized to unit sum. The continuity equation relates the rate of change per unit ln a to the integral of peculiar mass flux dotted with the gradient of the weight, divided by the Hubble rate in proper coordinates. Trapezoidal integration over the four epochs gives a mean change of +0.014569 in ΛCDM and −0.001910 in QUMOND. Direct changes with the same smooth weight average +0.014553 and −0.001834. The signs agree at 2,002 and 2,013 centres respectively. The [residuals](history.json) include sparse sampling in time. These estimates use saved velocities and cannot reproduce the fluxes at each solver step or establish rotational support.

## Reproduction

The [tests](tests.log) cover uniform and converging gas, translation along a density gradient, periodic boundaries, coverage and time integration. In `series.npz`, `labels` maps rows to centres. Each stage and model has columns for mean density, weighted density, the rate inferred from velocities and the bulk contribution to that rate. The [submitted commands](commands.psv) and [dependencies](followup.psv) record how jobs 1898905 and 1898906 extend the series after the outputs near redshifts 49 and 39 pass their checks. These jobs read data only. Verify this directory with `sha256sum --strict -c grammar.sha256 followup.sha256` and the plot directory with `sha256sum --strict -c grammar.sha256`.
