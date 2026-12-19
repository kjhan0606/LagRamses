# Fixed regions before the z ≈ 9 parent comparison

Grammar 1790861 replayed the analysis at z ≈ 49 on the calibrated parent
snapshots 1781089 and 1781202. It reproduced all 48 rows from
[1790291](../peak_reference_aperture_evolution_1790291/) and tested that
subtracting the same epoch produces zero change. The final column in
the replay repeats z ≈ 49. It contains no information from z ≈ 9.

For a gas contrast relative to the cosmic mean, subtract the mean
contrast in the 224 surrounding cells from that in the central 33
cells. The two spheres use comoving radii 0.78125 and 1.5625 Mpc/h.
The centres and sampling grid remain fixed.

| Site | Model | Excess at z = 99 | Excess near z = 49 |
|---|---|---:|---:|
| l_PP | ΛCDM | 0.03038 | 0.08927 |
| q_PP | ΛCDM | 0.02216 | 0.06972 |
| l_PP | QUMOND | 2.052 × 10⁻⁶ | 6.991 × 10⁻⁶ |
| q_PP | QUMOND | 2.826 × 10⁻⁶ | 4.284 × 10⁻⁵ |

The order of the two sites depends on the model. We chose the sites
using early information, so this is a pilot. The two models also
differ in background and initial transfer functions. A comparison
at these sites cannot isolate gravity or test a rotation curve.

## Subsequent calculations

Grammar jobs 1790857 and 1790858 use 5619937c. Each starts from z = 99
with the same binary, initial fields and transport scheme as its
earlier run. The uniform parent survey uses 256³ cells in 100 Mpc/h.
It checks candidate growth before the imposed reionization at z = 8.5.
The coarse parent includes cooling, heating, metals and stellar feedback.
It has no resolved sink or AGN physics. Dust and radiation transport
are off. The checks reject stellar births. The separate zooms include
the active stellar and AGN modules.

The [clock calculation](../peak_parent_clock_1790852/) predicts a =
0.10003091600664463 at the first crossing of a = 0.1. Job 1790858
requires success of 1790857 and verifies the actual output epoch before
launching. A change in the QUMOND step invalidates the forecast.
The launcher uses 16 MPI ranks for QUMOND and eight for ΛCDM, with
16 GiB per rank. Both namelists have noutput = 1, tout = 1e100 and
foutput = fbackup = 10⁹. No backup is planned. One dump per job
requires about 8.6 GiB combined, with a 10 GiB budget for each job.
The file system had 155 TiB free when the files were checked.

* `/gpfs/kjhan/RAR_QUMOND/runs/peak_parent_z9_1790857/effective.nml`
  has aout = 0.1 and nstepmax = 1500. The earlier QUMOND dump was
  3,629,329,768 bytes.
* `/gpfs/kjhan/RAR_QUMOND/runs/peak_parent_z9_1790858/effective.nml`
  has match_aout enabled, aout = 0.10003091600664463 and nstepmax = 512.
  The earlier ΛCDM dump was 5,508,377,264 bytes.

Job 1790865 uses c49f6813 after 1790858 and 1790861 pass. It compares
the same six sites, all four radii and both models. The central contrast
and enclosed mass can evolve differently because of the surroundings
and advection. No new snapshot is requested by the analysis.
