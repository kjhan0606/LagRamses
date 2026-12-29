# How much does bulk motion change the overlap in G451?

Both zooms mark the same padded high-resolution region at redshift 99.
The gas densities differ at the outset. A bulk displacement of the gas
can change the spatial overlap even if each distribution moves rigidly.
We use the [measured centres of mass](../g451_tracer_1891778/history.json)
to test the size of the effect. No shift is fitted to the overlap.

For each model, we subtract the initial comoving centre of mass from the
centre at a later epoch. We translate the evolved gas by the negative of
the resulting displacement. Each centroid returns to the original
position in the corresponding model. The initial offset between the two
models remains. As a separate check we translate the initial gas in
each model forward by the displacement measured at redshift 58.832.
The forward calculation excludes internal evolution by construction.

We treat the tagged mass as uniform inside each leaf cell. The
[analysis](../../tools/g451_drift.py) computes the intersection volumes
of shifted cells with a grid of spacing $25/1024$ comoving Mpc/$h$.
Summing adjacent bins gives the two coarser grids. Each overlap sums
the lesser of the two normalized masses at each position. Normalization
uses all tagged mass in the corresponding model. The code limits the
absolute mass outside the central crop to less than one part in
$10^{12}$ of the total in each map. The fixed-grid measurements at
$256^3$ must reproduce the archived overlaps to within $10^{-10}$.

## Bulk displacement and internal evolution

| Redshift | Difference between displacement vectors (comoving kpc/$h$) | Overlap at fixed coordinates (%) | Overlap after reversing bulk motion (%) |
| ---: | ---: | ---: | ---: |
| 99.000 | 0.00 | 97.919 | 97.919 |
| 84.471 | 8.53 | 96.909 | 97.425 |
| 71.082 | 18.18 | 95.549 | 96.762 |
| 58.832 | 28.09 | 93.986 | 95.872 |

On the original $256^3$ grid, reversing the bulk motion restores 1.886
percentage points of a 3.932 point decline. Translating the initial
maps forward gives 95.511% overlap. The forward and reverse experiments
test different gas distributions. The minimum in the overlap statistic
is nonlinear. Neither experiment gives an additive decomposition into
the effects of bulk motion and internal evolution.

| Analysis grid | Initial overlap (%) | Final overlap (%) | Final overlap after reversal (%) | Fraction of loss recovered (%) |
| ---: | ---: | ---: | ---: | ---: |
| 256³ | 97.919 | 93.986 | 95.872 | 47.96 |
| 512³ | 97.525 | 93.311 | 95.226 | 45.44 |
| 1024³ | 97.119 | 92.799 | 94.741 | 44.95 |

The last column divides the gain after reversing bulk motion by the
decline from redshift 99 to 58.832. At each of the two coarser spacings
we changed the grid origin by zero or half a bin along each axis. The
eight values span 47.81% to 48.18% at 256³ and 45.41% to 45.57% at 512³.
The calculation at 1024³ uses only the original grid origin. All grids
sample the same snapshots. Varying the analysis grid cannot establish
convergence of the hydrodynamics.

Bulk motion alone fails to reproduce the measured loss of overlap.
Internal motions and numerical mixing can both change the distribution
of the tracer. The two cosmologies also differ in the initial density,
velocity, matter content, and expansion history. The result cannot
isolate a change in gravity or identify the descendants of individual
gas parcels.

## Reproduction

Grammar job 1892254 completed in 260 seconds. The job read both sets
of initial conditions and six checkpoints. The later QUMOND-only entry
in [snapshots.txt](snapshots.txt) has no partner and was skipped.
No new snapshots were written. The synthetic tests checked fractional
translations, mass conservation, and subdivision of uniform cells.
Use `sha256sum --strict -c artifacts.sha256` to verify the compact files.

In [drift.json](drift.json), each pair gives fixed and shifted overlap.
The second value under `initial` describes the forward translation to
the last common epoch. All other second values reverse the measured
displacements since the initial epoch. Each shift vector in the file
describes forward motion. The first pair for each grid uses the
original origin. Subsequent pairs follow binary order in x, y, z with
z varying fastest.
