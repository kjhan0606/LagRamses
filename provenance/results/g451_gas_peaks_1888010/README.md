# Where early gas peaks lie in the G451 volume

At redshift 58.83 the two models have no gas peaks within four grid
intervals of one another under the [specified selection](../../g451_gas_peaks_selection.md).
This outcome is common when the catalogues are displaced. Of all
16,777,216 periodic integer translations, 8,988,315 (53.57%) yield
no such neighbour. With only seven QUMOND peaks, the absence of a
close neighbour provides little leverage on spatial correspondence.

At redshift 99 the disparity in peak counts is already large. In
QUMOND the six signed fundamental modes account for
[99.83% of the initial gas density variance](../g451_expansion_1884603/)
on the base grid. The counts compare two complete sets of inputs and
evolution equations in one periodic volume. They cannot identify which
gravity law caused the difference.

## Local maxima

We average gas in a sphere of radius R. A peak must exceed the cosmic
mean and all other smoothed densities at centres within R, and its
instantaneous expansion rate D must be below one. We use the same rules
for both fields. The primary R is 0.390625 comoving Mpc/h, or four
grid spacings in the 25 comoving Mpc/h box. The column headed “unique”
counts isolated pairs with one neighbour in each direction within R.
The last column counts translations with no neighbours, including the
original alignment if it qualifies.

| Redshift | R in grid spacings | ΛCDM peaks | QUMOND peaks | Unique | Zero-neighbour translations |
|---:|---:|---:|---:|---:|---:|
| 99 | 2 | 48,089 | 1 | 0 | 15,216,463 |
| 99 | 4 | 5,944 | 1 | 0 | 15,263,198 |
| 99 | 8 | 767 | 1 | 0 | 15,173,363 |
| 58.832 | 2 | 37,689 | 9 | 1 | 8,470,687 |
| 58.832 | 4 | 5,556 | 7 | 0 | 8,988,315 |
| 58.832 | 8 | 746 | 7 | 1 | 8,488,156 |

At redshift 58.83 and R = 4, moving the QUMOND catalogue gives a mean
of 0.592 QUMOND peaks with a ΛCDM neighbour and a mean of 0.595 ΛCDM
peaks with a QUMOND neighbour. Both central 90% ranges run from zero
to two. The displacements preserve the internal spatial correlations.
They do not provide independent realizations of the primordial field.

Keeping the R = 4 lists and allowing eight grid spacings for a match
produces three edges. One pair is isolated. A second QUMOND peak has
two ΛCDM neighbours. Counting only isolated pairs loses this distinction.
The [catalogue](peaks.csv.gz) gives the positions, density ratios and
expansion rates of both models at each selected position, along with
the number of neighbours within R in the opposite model.

## The volume containing dense, slowly expanding gas

The four-cell aperture covers 257 grid centres. At redshift 58.83 the
gas exceeds the cosmic mean density and expands more slowly than its
background at 7,834,487 ΛCDM centres and 8,289,741 QUMOND centres.
Both conditions hold in both models at 4,575,947 centres. These
positions cover 58.41% of the ΛCDM selection and 55.20% of the QUMOND
selection. Of the 4,693,150 centres meeting both criteria in both
initial fields, 4,255,381 still do so at redshift 58.83. The comparison
tracks fixed coordinates. Gas can cross every boundary.

![Joint distribution of the fractional gas expansion rates](expansion.png)

[PDF](expansion.pdf) · [Histogram](joint.json.gz) · [Rendering script](plot.py)

Each panel counts the same 256³ centres in bins of the two D values at
R = 4. D = 1 marks expansion with the local background in each model.
The vertical scales differ. Colours give the number of centres per bin
on a common logarithmic scale. The markers identify the G451 centre
and the QUMOND parent peak at fixed coordinates. The 41.8% of positions
at redshift 58.83 with D below one in exactly one model come from the two
off-diagonal quadrants. This criterion places no cut on density. No
sphere at R = 2, 4 or 8 has negative D in either output or either
initial field. These are pre-collapse measurements. They do not
determine the fraction of galaxies with a counterpart.

## Verification

Grammar job 1888010 used one CPU for 2 min with a peak of 3.71 GiB.
It verified the initial fields and the two stored outputs, reproduced
the [prior volume counts](../g451_box_expansion_1885302/) and the
direct sums at both fixed centres for all three radii. Small periodic
test grids check strict maxima, ties, associations across boundaries,
empty catalogues, multiple neighbours and every translation. The
calculation wrote no new snapshots. The [batch script](job.sbatch)
uses the [recorded revision](revision.txt). The input manifest refers
to the original analysis directory on Grammar.

[Full counts](catalogue.json) give neighbour multiplicities, translation
histograms and changes at the initial peak positions. Four-state vectors
and transition matrices use the order neither, ΛCDM only, QUMOND only,
both. Rows refer to the initial fields and columns to redshift 58.83.
The [output checksums](artifacts.sha256) cover the batch products.
The plot reads only the archived histogram and anchor values.
