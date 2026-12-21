# Tracing dark matter into the wide zoom

The [origin tracer](peak_origin9_2026-12-21.md) follows gas. To select
the matching dark matter region in ΛCDM we traced particle IDs to
the original GRAFIC lattice. [The plan](peak_idtrace_plan_2026-12-21.md)
defines the two distinct masks. One is the origin sphere of radius 12
parent intervals around (15, 226, 88). The other is the actual L11
refinement mask with its buffer and the shift applied by lagMUSIC.
The CDM positions used for apertures include displacements. The labels
of the original Lagrangian sites do not.

## Initial particle table

[Grammar 1799894](results/peak_idmap_1799894/) at d2f3c2a6 ran the
verified executable of the [wide parent](peak_lwide_2026-12-21.md)
on eight MPI ranks with 32 GiB per rank. The [job](tools/peak_idmap.sbatch)
checked the GRAFIC files and ran the same L8 gas and CDM setup.
The uniform parent uses FFTW, cooling and heating, star formation and
enrichment. AGN, dust and radiative transfer are off on this coarse mesh.
The log confirms the baryon header and the FFT solve. This is an
initial snapshot for tracking particles.

The effective input is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_idmap_tEkUg3xX/effective.nml`.
With noutput = 1 the sole scheduled aout was 0.009999999776482582
(z ≃ 99), tout = 10¹⁰⁰ and foutput = fbackup = 10⁹. The step cap
was two. We expected one 5.2 GiB snapshot with 82.1 TB free.
The 63 s run wrote one snapshot of 5,508,377,264 bytes at step zero
and no backup. The repository contains the inputs and checksums.

[Job 1799907](results/peak_idtrace_1799907/summary.json) at f5714a43
verified all 16,777,216 particles. Inverting the three initial
displacements recovered every lattice site exactly once. The maximum
position error was 1.42 × 10⁻¹⁴ parent intervals. Only four IDs match
the one-based C-order index of the (x, y, z) lattice. A further
32,438 particles have an initial position outside their source cell.
Thus neither ID order nor simply rounding the particle position
provides the required mapping.

All 7,153 origin cells have all 512 L11 descendants marked. In total
the mask fully covers 10,455 parent cells and partially covers 2,831.
At the initial epoch, the radii 0, 2, 4 and 12 contain 1, 33, 257 and
7,153 particles respectively, all from the selected region. The
archived z ≃ 49 run 1780511 has different GRAFIC displacement hashes.
It cannot serve as a later output of this realization.

## Endpoint analysis

Job 1799915 at b0548b31 exercised the endpoint reader on the earlier
output 1795166. That run failed its energy test. Its data are excluded
from the scientific comparison. This test only verifies that the
initial mapping can be reproduced and the ID join and aperture counts
can be computed for an evolved snapshot of the same format.

The [endpoint job](tools/peak_idtrace.sbatch) requires the successful
wide ΛCDM parent and repeats the initial measurement. It will save the
initial lattice coordinates of particles arriving within 12 parent
intervals. This facilitates later checks of coarser contamination in
the zoom. The table alone cannot establish a galaxy-scale mass
resolution or the fraction of gas from the same starting region.
