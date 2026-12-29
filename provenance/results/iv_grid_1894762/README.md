# The initial radial response at two resolutions

Grammar 1894762 compared the [coarse](../iv_live_1894544/)
and [fine](../iv_live256_1894748/) initial steps of the same
DDO 154 disc. The uniform meshes have cell widths of 156.25 pc
and 78.125 pc. All seven annuli have a fixed width of 156.25 pc.

## What agrees

The external field in QUMOND increases from 0.003 to 0.03 a₀
perpendicular to the initial disc. The strong minus weak radial
acceleration is positive at all seven radii in both calculations.
At 5.876 kpc the mean gas response is +0.18513 km/s per Myr
on the coarse grid and +0.18598 on the fine grid. Positive denotes
an outward difference. The gas can still move inward in either case.

| Quantity | Relative L2 difference across seven radii |
| --- | ---: |
| Initial change in radial force, strong minus weak | 0.330% |
| Change in mean radial velocity per unit time, strong minus weak | 0.332% |
| Initial change in radial force, halo minus weak | 1.104% |
| Change in mean radial velocity per unit time, halo minus weak | 1.110% |

Each percentage uses the finer profile for normalization. We divide
each branch's velocity increment by its actual step duration before
subtracting. The coarse interval is 0.09859 Myr and the fine interval
is 0.06207 Myr. The initial strong minus weak difference in the radial
RAR contrast D from gravity changes from −0.15574 to −0.15527 dex.
All three branches have the same initial rotation within each grid.

## What remains open

The initial azimuthal force difference averages to almost zero by
symmetry. Relative changes normalized by that near-zero acceleration
are meaningless. The measured azimuthal velocity response per unit
time differs by 78.8% in L2, although the largest absolute difference
between grids is only 0.000035 km/s per Myr. An effect growing
nonlinearly in time would itself change the average rate between
these unequal first steps. The [earlier 20 Myr result](../iv_disc_1894638/)
needs a comparison at the same physical epoch.

The two meshes do not establish the order of convergence. The test
isolates the sudden response of one adiabatic disc. It cannot show
which cosmology best describes observed H I rotation.

[Profile comparison](grid.json) · [Fine rings](response.csv) ·
[Initial force check](summary.json) · [RAR differences](delta.json)

## Scheduled comparison

Array 1894770 runs the weak field, strong field and Newtonian halo as
tasks 0, 1 and 2 under revision cb479f6a0. Up to two can run at once.
Each uses four CPUs, 24 GiB, at most 5.5 hours, and one HDF5 dump at
the end of the short 20 Myr evolution. Periodic dumps and backups
remain suppressed. The files go under
`/gpfs/kjhan/RAR_QUMOND/runs/iv_live256_1894770_{weak,strong,halo}/`.
Each branch has its own subdirectory with the same branch name and
the effective namelist. The runner compares it to the coarse namelist
before launch.

Job 1894771 at revision 7dfd676bd waits for all three to succeed.
It measures the same profiles, energy and momentum diagnostics,
and RAR terms. The simulated spectra use conservative averaging
of the fine mass and momentum onto the coarse emission mesh to keep
the observing grid fixed. These jobs are separate from the G451
cosmological zoom and have lower scheduling priority.
