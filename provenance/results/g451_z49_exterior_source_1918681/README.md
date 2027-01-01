# Where does the uniform exterior field approximation lose accuracy?

Grammar job 1918681 reads the verified pre-stellar QUMOND snapshot
1804835 at redshift 48.982 and samples the two previously resolved gas
peak frames. It keeps the source cutouts and the 256³ and 512³ periodic
meshes of the [original calculation](../g451_parent_rings_1916772/).
The calculation uses the second Poisson equation of
[QUMOND](https://arxiv.org/abs/0911.5464).

For each window we compare the full acceleration with the sum of the
exterior-only solution and the interior solution with a uniform
exterior Newtonian field. The ordinary density contributions cancel
in this difference. We subtract the three effective density sources
and split the residual in the original window. Two linear Poisson
solves give the contributions of the residual source inside and
outside the cutout. Each solve uses the periodic zero-mode convention.
The two measured accelerations recover the residual of the nonlinear
solves at each azimuth. The ring table records signed medians, RMS
accelerations and closure errors. The spatial split describes the
sources of the force error within this choice of window.

Eight tests passed on synthetic inputs. A separate check reproduced
the preceding Newtonian and QUMOND accelerations, Poisson residuals
and effective sources bit for bit on three mesh sizes, with and
without a uniform imposed field. [Solver comparison](solver-parity.txt).

The analysis requests two CPUs, 32 GiB and 30 minutes. It reads one
existing snapshot and writes a compact force table with zero simulation
snapshots and zero backups. We expanded the eligible partition list
after the native submission check gave an earlier potential allocation.
The job kept ID 1918681. Its source revision is recorded in
[revision.txt](revision.txt).
