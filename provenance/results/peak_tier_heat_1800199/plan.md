# What changes when the central region reaches level 14?

[The initial hierarchy](peak_tier_2026-12-21.md) puts the seven central
parent cells entirely on L14. The [mask counts](results/peak_tier_origin_1800099/summary.json)
show why the parent histories matter. At a radius of two L8 intervals,
only seven of the 33 original cells are fully covered. The other 26
straddle the edge of the L14 mask. The fraction of this initial volume
on L14 rises from 84.57 to 87.20 per cent with the expected ΛCDM
buffer. This fraction describes geometry. It does not tell us what
reaches a galaxy. Job 1800106 checks the original cells of the CDM
particles arriving at z ≃ 9 after the ID analysis 1799921 succeeds.

## The older L11 run has different initial fields

[Grammar 1800095](results/peak_tier_compare_1800095/summary.json)
reconstructed the 3,662,336 positions in the original L11 aperture.
For each L11 site we averaged its descendants by volume across all
occupied levels. We verified that the volumes sum to one at every site.
All velocity differences below refer to gas. Q denotes baryon-only
QUMOND on a Λ background, L denotes ΛCDM and N is the Newtonian
control for Q with identical baryon inputs and expansion.

The first two columns give the rms change in the initial peculiar
velocity after removing each aperture mean. The next two measure how
the change in the initial Q − L difference would alter the free-decay
reference at a = 0.01007596192292711. We multiply the initial difference
by the ratio of initial to final scale factor. The last column is a
scale for comparison from the [earlier paired evolution](peak_r2_response_2026-12-21.md).
It is a measured Q − N velocity difference. All values are in km/s.

| Radius in L8 intervals | Q change | L change | Shift with old L11 | Shift with matched L11 | Earlier Q − N |
|---:|---:|---:|---:|---:|---:|
| 2 | 0.000340 | 0.18261 | 0.18121 | 5.07 × 10⁻⁷ | 0.02085 |
| 4 | 0.001247 | 0.19863 | 0.19695 | 2.10 × 10⁻⁷ | 0.03689 |
| 12 | 0.000302 | 0.18275 | 0.18136 | 3.98 × 10⁻⁸ | 0.07855 |

The shift with the older L11 realization is 8.69 times the earlier
response to changing gravity at radius two. Even the rms difference
in the initial ΛCDM gas density contrast is 25.94 per cent of the
older field's rms there. The same seeds across different grid layouts
do not suffice for a convergence study.

## A control drawn from the same realization

[Grammar 1800105](results/peak_tier_cut_1800105/summary.json)
links the actual L8–L11 fields from 1800054. Only the terminal mask
changes. It now covers all eight children of each of the 778,272
flagged L10 cells. The executable should see 6,226,176 marked L11
cells and, after ΛCDM buffering, 24,032,317 particles across all
levels. The two new mask files together occupy about 116 MiB.

[Grammar 1800122](results/peak_tier_pairs_1800122/summary.json)
verified shared file identities and both terminal masks. We compared
each split cell with its eight children at L11, L12 and L13. The rms
differences divided by each parent field's rms are below 2.8 × 10⁻⁸
for the gas density contrast, each gas velocity component averaged
by volume, and each CDM displacement and velocity component. The
earlier analysis 1800114 failed while locating the checksum file.
Its failure handler also wrote a marker in the input directory,
which stopped 1800121. The input hashes passed. The marker is
preserved with 1800121. Both paths now use absolute directories.

Gas momentum requires a separate check. The volume mean of velocity
differs from the mass mean by the density–velocity covariance divided
by the mean density. At radius two the rms difference between the
coarse ΛCDM velocity and the mass-weighted velocity of its descendants
is 0.01334 km/s. The corresponding volume-weighted difference is
5.10 × 10⁻⁷ km/s. Report the mass-weighted initial offset explicitly
in a momentum comparison. A later velocity residual need not arise
solely from the gravitational force.

## Tests with lagRamses

All four tests use a single step at z = 99. The first pair uses
revision 2a446cc8. The coarse controls use 8e42a5fe. The paths below
are relative to `/gpfs/kjhan/RAR_QUMOND/runs/`.

| Model | Finest input | Grammar | Effective input |
|---|---:|---:|---|
| QUMOND | 14 | 1800082 | `peak_tier_first_q_61Q0Md8Q/effective.nml` |
| ΛCDM | 14 | 1800083 | `peak_tier_first_l_WfxEKGB3/effective.nml` |
| QUMOND | 11 | 1800127 | `peak_tier_first_q_eHiXlFS2/effective.nml` |
| ΛCDM | 11 | 1800128 | `peak_tier_first_l_IaTAruAv/effective.nml` |

Each job requests 256 GiB in total on shared nodes. QUMOND uses
16 MPI ranks and ΛCDM uses eight. Both use noutput = 1, aout = 1.1,
tout = 10¹⁰⁰ and foutput = fbackup = 10⁹. No output epoch lies in
the integration interval. Each job allows up to 8 GiB for diagnostics
and requires zero snapshots and backups. Available space was 79.8 TB
for the fine pair and 78.9 TB for the controls. Estimated sizes per
full dump were 7–12 GiB and 5–8 GiB, respectively.

The runs enable cooling, heating, stellar and AGN feedback and
metal enrichment. Dust and radiative transfer are off. The birth
level and cloud widths follow each mesh for startup only. Both
models now log local thermal changes. The [runner](tools/peak_tier_first.sh)
checks the solver and the gas and particle inventories. This step
cannot measure a rotation curve, establish feedback performance or
demonstrate convergence of QUMOND forces at an AMR boundary.
