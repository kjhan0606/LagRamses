# Crossing CDM particle catalogues and force meshes

Grammar 1778323 used the [L13](../peak_cut13_lcdm_1778200/) and
[L14](../peak_zoom_lepoch_1776871/) snapshots at the same epoch. We
selected 343,765 and 2,753,981 particles, respectively, within 68 L14
cell widths along each axis from the centre. Their masses agree with
the finest particle mass in each run. The coarse particles have eight
times the mass of the fine particles.

We deposited both evolved catalogues by cloud in cell on both grids.
For each combination we subtracted the mean cosmological CDM density,
tapered the contrast over the outer eight fine cell widths along each
axis and solved the periodic discrete Poisson equation locally.
The force uses the four-point gradient in poisson/force_fine.f90. A
sinusoidal mode tests its sign and amplitude at both spacings. We
averaged fine accelerations over octets before comparing increments
in the central 48³ coarse cells. We removed the mean increment for
each axis as in the [measured AMR comparison](../peak_cut13_plot_1778241/).

Let A, B, C and D be the resulting vectors of increments for the
coarse catalogue on the coarse grid, fine catalogue on the coarse
grid, coarse catalogue on the fine grid and fine catalogue on the fine
grid, respectively. Let T be the actual L13 minus restricted L14
difference from lagRamses, which includes gas and the full environment.
The table reports the projection X·T/(T·T) for each change X.
The last column gives the norm of A−D−T divided by the norm of T.
The local box has a half width of 66 fine cells.

| Separation (pc) | A−B | B−D | A−C | C−D | A−D | Relative mismatch |
|---:|---:|---:|---:|---:|---:|---:|
| 182 | 0.456 | 0.537 | 0.649 | 0.344 | 0.994 | 0.0836 |
| 365 | 0.661 | 0.335 | 0.729 | 0.268 | 0.996 | 0.0665 |
| 729 | 0.733 | 0.264 | 0.763 | 0.234 | 0.997 | 0.0641 |
| 1458 | 0.786 | 0.211 | 0.794 | 0.203 | 0.997 | 0.0693 |

The native local contrast A−D closely follows T. Reducing the half
width to 60 fine cells gives a relative mismatch of 0.072–0.094.
At 729 pc the previous discrepancy was 12.26% of the restricted L14
increment rms. The 6.41% here is relative to that discrepancy itself.

Changing catalogues first gives a projection of 0.733 at 729 pc.
Changing catalogues after refining the mesh gives 0.234. Their
difference of 0.499 measures the interaction in projection. The two
terms in either path also partly cancel as vectors. These projections
cannot be interpreted as independent variance fractions. Changing
catalogues changes both sampling and the evolved positions. A fine
grid with coarse particles can undersample the mass distribution.
These calculations do not isolate a pure particle mass effect or
demonstrate convergence in a galaxy. For a subsequent zoom, change
both mass and force resolution together and compare the accelerations
directly at the physical radii of interest.
