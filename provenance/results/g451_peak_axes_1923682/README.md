# Centre and axis selection in the pre-stellar G451 QUMOND zoom

The [figure](geometry.pdf) and [measurements](changes.csv) show how
the choice of gas peak and ring plane changes the median outward
peculiar acceleration between redshifts 48.982 and 39. All sampled
medians at 8, 12, and 16 proper kpc point outward. Neither output
contains stars. The measurement probes gas before disc formation.

## Dependence on geometry

We found the maximum hydrogen number density in cells with a
tracer mass fraction above one half. We defined the ring plane
from the angular momentum of gas within 2 proper kpc. We sampled
each native field at both comoving centres and in both planes,
subtracting the acceleration at the adopted centre. The four
combinations isolate the effects of moving the centre and
changing the axis. An additional selection uses the gas peak in
the 2,015 registered parent cells. The comoving position in the
additional selection stayed the same. The measured centre
contribution vanishes at every radius for the additional selection.

For the tracer selection, let $g_{ij}$ denote the outward median
at redshift 39 with centre $i$ and axis $j$. Index 0 refers to
the earlier choice and index 1 to the later choice. We move the
centre at fixed axis and then change the axis at fixed centre.
Reversing the order gives a second estimate. The mean changes are

$$
C = [(g_{10}-g_{00})+(g_{11}-g_{01})]/2,\qquad
A = [(g_{01}-g_{00})+(g_{11}-g_{10})]/2 .
$$

The sum $C+A=g_{11}-g_{00}$ holds for any interaction between
the two choices. The assignment splits the interaction equally.
The split describes the measurement geometry and has no unique
causal interpretation.

| Proper radius (kpc) | Fixed centre and axis | Centre | Axis | Reselected | Centre share of geometry |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8  | +3.25 | −16.67 | −11.67 | −25.09 | 58.8% |
| 12 | +5.84 | −17.90 | −15.98 | −28.05 | 52.8% |
| 16 | +2.92 | −14.80 | −12.66 | −24.54 | 53.9% |

The first four changes are percentages of the outward acceleration
at the earlier epoch in the earlier frame. Values use 256 azimuths.
The first column of changes measures the difference at fixed
comoving centre, fixed axis, and fixed proper radius. Adding the
next two columns gives the fourth before rounding. The final column
gives $100C/(C+A)$. At 8 proper kpc the full change in geometry
reduces the acceleration by 28.34 percentage points.

## Angular sampling and a spherical comparison

Four interleaved sets of 64 azimuths sample the same ring at
different starting angles. The first set reproduces the
[earlier results](../g451_z39_exterior_1923641/). At 8 proper kpc
the change for the earlier centre and axis ranges from −3.0 to
+6.0 per cent. The sign depends on angular sampling. Selecting
the peak and axis at each epoch gives decreases of 24.2 to
28.2 per cent in all four sets. The left panel shows the 256-point
medians and the range for the four subsamples. The right panel
shows the two mean contributions and the range across substitution
orders. The bars are offset slightly for clarity. Neither range
represents a statistical confidence interval.

We averaged the radial projection over spheres to remove the
choice of axis. At 8 proper kpc the area mean from 1,152 directions
fell by 0.95 per cent at the earlier comoving centre and by 18.69
per cent with the centre selected at each epoch. The respective
decreases were 1.17 and 18.55 per cent with 288 directions.
Spherical means and medians on a ring sample different parts of
the gas distribution.

## Reproduction

Grammar job 1923682 read checkpoints 1804835 and 1910324 in separate
processes. Both passed the checkpoint and time checks. The job took
23 seconds and wrote no snapshots or backups. The [source revision](revision.txt)
identifies the script, tests, and Slurm recipe. The [accounting](accounting.psv)
records the replacement of two pending serial jobs before either
started. The parallel ΛCDM calculation 1923684 awaits the paired
analysis 1923299 and has no measurements in the QUMOND table.

The [native measurements](axes.json) use positive inward acceleration
in metres per second squared. The CSV uses outward magnitudes for
the three force columns. The other changes and shares are percentages.
For each spherical mean the denominator is the earlier spherical
mean. Phase index −1 indicates all azimuths. Indices 0 through 3
select every fourth point beginning at the given index.

Run `sha256sum -c bundle.sha256` to check the archive. Run
`python3 verify.py | cmp - changes.csv` to verify the two orders,
the sum of the changes, the common resolution cuts, and the
coincident centres. Run `python3 plot.py` with Matplotlib to
rebuild the figure. The original Slurm manifests refer to the
input files and software on Grammar.
