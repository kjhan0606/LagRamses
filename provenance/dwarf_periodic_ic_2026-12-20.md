# Inheriting the periodic dwarf parent in a two-fluid zoom

The 512³ dark matter calculation selects candidates at z = 0. Its
one-fluid initial conditions start at z = 49. A zoom that follows
a candidate should reproduce its underlying random field even
when the start time and the transfer functions change. Group 973
is a technical test. Its coarse halo falls below 500 particle
equivalents for four of five centres, and the earlier mass selection
was specific to one high stellar mass-to-light ratio for DDO 47.

[Original run 1757119](results/g973_ic_1757119/) used a periodic
256³ mesh for density convolution. MUSIC then generated the next
level over a subvolume. The local replacement of the coarse modes
did not reproduce the noise of the 512³ periodic selection run,
despite identical integer seeds. Changing the transfer mesh does
not require changing the RAMSES base grid.

## Controlled change

[Grammar 1794390](tools/g973_tf9.sbatch) changes only
`levelmin_TF` from 8 to 9 in the archived lagMUSIC configuration.
Both runs use the same binary (lagMUSIC 4b81ae9), ellipsoid, transfer
table at z = 99 and seeds on levels 8–12. Both request level 8 as
the base for the Poisson solve and GRAFIC output. The trial writes
to `/gpfs/kjhan/RAR_QUMOND/initial_conditions/g973_tf9_1794390`.
The 16 GiB allowance covers the noise cache and initial conditions.
No evolution or snapshot is requested.

[Grammar 1794395](results/g973_phase_1794395/phase.json) compares
the binary64 noise arrays in xyz order. The translation in units
of level 9 is (−112, 182, 68). The 989 traced parent cells include
7,912 level-9 cells. The relative rms is the norm of the difference
divided by the norm of the original periodic samples.

| Noise sample | Relative rms | Correlation |
|---|---:|---:|
| Original zoom at the traced sites | 0.066996 | 0.997756 |
| New zoom at the traced sites | 0 | 1 |
| New zoom against the parent displaced by one x cell | 1.41011 | 0.01162 |

All 134,217,728 registered values agreed exactly. This result
concerns the periodic white noise. It does not imply that the
one-fluid density and velocity fields should equal the CDM or
baryon fields of the two-fluid zoom.

[Grammar 1794396](results/g973_phase_1794396/fields.json) rechecked
the original particle displacements and centred cloud-in-cell
stencils. All 4,050,944 traced children had complete stencils.
Eight had fewer than four additional layers. The smallest margin
was three cells. This counts initial sites, not final halo members.

## Which Fourier modes changed?

[Grammar 1794399](results/g973_modes_1794399/modes.json) reconstructed
the changes in each nested noise cube from the corresponding patch
of its parent. With unitary FFTs and parent side length m, the
coefficient at integer wave vector k gains the phase
exp[−iπ(kx + ky + kz)/(2m)]. The two cell centres differ by a
quarter of a parent cell along each axis. MUSIC replaces a mode
only if all three absolute indices are strictly smaller than m/2.
The other modes include the coarse Nyquist surfaces. The test
weights both members of a complex conjugate pair and checks the
result against the sum of squares in real space. An analytic cosine
tests the phase sign. A displaced parent and a fine Nyquist signal
test the separation.

| Level | Traced sites | Relative rms change on trace | RMS change per unreplaced Fourier mode | Unexplained norm / norm of change |
|---|---:|---:|---:|---:|
| 10 | 63,296 | 0.02345 | 3.17 × 10⁻¹⁶ | 1.40 × 10⁻¹⁴ |
| 11 | 506,368 | 0.00829 | 5.09 × 10⁻¹⁶ | 6.86 × 10⁻¹⁴ |
| 12 | 4,050,944 | 0.00293 | 3.60 × 10⁻¹⁶ | 1.40 × 10⁻¹³ |

The last two columns use the entire convolution cube on each level.
The changes follow from the inherited modes to numerical precision.
This check uses a fixed rectangular hierarchy. Different targets
can have different noise windows and need independent registration.

## Transfer range

The z = 99 table used here extends to 1525.20 h/Mpc. It covers
the level-12 diagonal but falls short of the 1783.04 h/Mpc required
at level 13 in the same box. For level 13 the separate
[ΛCDM](results/lcdm_peak_l13_ic_1772684/README.md) and
[baryon-only](results/qumond_z99_l13_transfer_1767533/README.md)
tables extend beyond that limit. The latter encodes a GR baryon
transfer for a diagnostic background. This noise check supplies no
relativistic MOND transfer function.
