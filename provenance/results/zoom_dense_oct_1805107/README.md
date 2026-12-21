# A local change of reconstruction allowed the dense gas test to reach step 32

The original integration stopped at [update 26](../zoom_dense_flux_1805095).
Grammar 1805107 used the same inputs and 2 MPI ranks. In a private
build from 150f2f33, each level-6 oct first evaluated the usual HLLC
update. When a child would develop nonpositive thermal energy, we
replaced the fluxes between that child and its three siblings across
the shared faces. Each face used one HLLC flux vector computed with
piecewise constant reconstruction for all 19 fields. The update
applied the same vector with opposite signs to the two cells.
We never reset the internal energy or changed the flux at the edge
of an oct. All choices followed the trial state, without specifying
an axis, step or cell identifier.

| Update | Cells flagged out of 64 | Cells changed | Minimum trial energy density | Minimum after flux replacement |
| --- | ---: | ---: | ---: | ---: |
| 26 | 4 | 16 | −2.659e−8 | 3.961e−8 |
| 27 | 4 | 16 | −2.416e−8 | 4.846e−8 |
| 32 | 4 | 16 | −7.067e−9 | 1.033e−7 |

Values are in code units. Each row uses the evolving state of this
experiment. The trial on update 27 already includes the changes from
update 26. The intervention recurred on every update from 26 through
32. It changed a quarter of the finest cells in each of those updates.
The maximum absolute sum of the changes within an oct was 1.14e−13
across all fields. This checks the local correction at equal volumes.
It does not test global conservation through cooling or source updates.

The solver exited with code zero after 32 updates. The batch job failed
while encoding a NumPy integer in JSON. Grammar 1805117 used revision
6ecf1dec to repeat the checks on the same output. It verified that the
only change to the analysis was the integer conversion. All 31 updates
with level-6 cells had positive thermal energy before and after the
first gravity half-kick. The largest reported relative Poisson residual
was 9.43e−10. There were no snapshots or backups.

This test covers one dense initial condition, one orientation and eight
leaf octs on a single rank. It cannot show that the same procedure
works across octs, ranks or levels. Its diffusion could affect gas
collapse. We have left the production solvers and both zoom chains
unchanged. If a zoom encounters this failure, compare its affected
faces and thermal history before choosing a remedy.

The run manifest refers to the directory in policy.txt. The validation
manifest and job.sbatch refer to /gpfs/kjhan/RAR_QUMOND/analysis/zoom_oct_check_1805117.
