# Deep AMR force recovery for a fixed spherical source

Grammar 1775251 used the wide build 1775113 and two isolated copies of
qumond_composite_runtime. Both record solver status. Only the two
fixed-epoch GMRES restart lengths differ between copies. Relative
tolerance 1e-9, 1200 iterations, FFT base preconditioning and source
parameters were common. No default solver or running job changed.

| Maximum level | Leaves | Restart 40 failure (relative residual) | Restart 200 iterations N/Q | Relative rms N/Q |
|---|---:|---|---|---|
| 22 | 17424 | Newtonian 2.70e-9 | 99 / 110 | 10.103% / 7.141% |
| 23 | 29520 | QUMOND 0.0728 | 114 / 140 | 3.014% / 2.172% |
| 24 | 85520 | Newtonian 0.00148 | 158 / 199 | 0.757% / 0.536% |

The default runs exhausted the iteration budget. A failed Newtonian
solve prevents the QUMOND solve. Inspect the individual logs since
COMPLETE means that all six outcomes were captured. The longer basis
costs an additional 160 double precision values per local leaf, about
1280 bytes per leaf, plus small dense arrays. This cost matters at
production size. The experiment does not justify a global default.

The Gaussian has sigma = 2^-22 box lengths at a = 1 in a 100 Mpc/h
cube. The code integrates the mass over each cell. It compares the
potential gradient to the outward gradient of an isolated spherical
solution with zero external field at radii from one to three sigma
(35.4 to 106.2 pc). The reported norm divides the vector error norm by
the reference norm. Cell centres in that shell differ between meshes.
The analytic QUMOND relation applies to this spherical reference.
Both potentials were solved numerically on the periodic octree.
The isolated reference omits the periodic images and mean subtraction.

The test uses a single rank and the native serial tree walk. It does
not check MPI partitioning, deep restart, or disc rotation curves.
1775203 stopped at the Newtonian solve. 1775226 failed MPI startup.
1775239 exposed an unbalanced test geometry at L23. The final test
includes a two-cell transition outside the common central volume.

Run `sha256sum -c artifacts.sha256` here. Full input records are at
/gpfs/kjhan/RAR_QUMOND/analysis/peak_deep_force_1775251.
