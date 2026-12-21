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

Grammar 1799921 at b533ec1c requires success of 1798809. It uses one
CPU, 16 GiB and 30 minutes and writes no simulation dumps. A failure
of the parent cancels the dependent measurement. No new startup data
from a failed job enter the ID map.

## Comparing the two gas tracers and CDM

The [joint analysis](tools/peak_supply3.py) compares two fractions.
Of all mass now inside radius R, the origin fraction comes from the
selected region. Of all the mass initially selected, the captured
fraction lies inside R now. For gas we use the measured conserved
tracer total and record any excursion of the tracer outside its
physical bounds. For CDM we count equal-mass particles by their
initial lattice sites. The particle labels and the advected gas
fraction measure different components. A difference can reflect
displacement, pressure and numerical mixing in addition to gravity.
Neither quantity is a gravitationally bound fraction.

[Grammar 1799933](results/peak_supply3_1799933/summary.json) at
13dea6a5 read both gas masks and density fields and reproduced the
independently measured initial gas fractions. All origin fractions
equal one at this epoch. The table gives the initial captured fractions.

| Parent radius | QUMOND gas | ΛCDM gas | ΛCDM dark matter |
|---|---:|---:|---:|
| 2 | 0.46135% | 0.46662% | 0.46134% |
| 4 | 3.59296% | 3.57347% | 3.59290% |
| 12 | 100% | 100% | 100% |

The joint analysis 1799944 at 5bcc46c4 requires both the original gas
overlap job 1798876 and dark matter trace 1799921 to succeed. It uses
one CPU and 4 GiB for up to ten minutes with no simulation dumps.
It checks the initial fractions again and reconstructs the CDM
counts from the coordinates in the arrival table. All z ≃ 9 entries
remain pending until the producers and this analysis pass.
