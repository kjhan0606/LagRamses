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

## Response of matter in the two-fluid initial conditions

[Generation](results/g973_tf9_1794390/) took 12 min 3 s on Grammar.
The metadata preserve the exact configuration, logs and file hashes.
The full grids remain on Grammar. The initial power spectrum table
and all five GRAFIC refinement masks match the original run byte for
byte. The [comparison](results/g973_phase_1794397/fields.json) uses
the same 4,050,944 Lagrangian sites in each run. Relative rms here
uses the original zoom field as the denominator, separately for each
Cartesian component.

| Field | x | y | z |
|---|---:|---:|---:|
| CDM displacement | 0.922% | 0.772% | 0.286% |
| CDM velocity | 0.922% | 0.771% | 0.286% |
| Baryon velocity | 0.919% | 0.768% | 0.284% |

The relative rms change of the baryon density contrast was 4.733%.
The denominator is the rms of δb. The
minimum gas density on the new level-12 rectangle was 0.515 times
the cosmic mean. All traced particles had complete stencils after
displacement. The count with fewer than four extra layers was again
eight. The comparison changes both the realization of the inherited
modes and the mesh for convolution. It cannot isolate their individual
contributions to the gas response.

[Grammar 1794420](results/g973_flow_1794420/flow.json) reproduced
the original signed cross spectra. [Grammar 1794422](results/g973_flow_1794422/flow.json)
compared linear density and negative velocity divergence with the
one-fluid parent. We used minus the divergence of the CDM displacement
as the linear CDM density contrast. In the zoom we combined the two
species by cosmic mass fraction. We corrected for the domain shift
and the cell-centre offset between the 256³ and 512³ meshes.
The comparison includes seven shells from 1 to less than 64 box
fundamentals. The least correlated shell spans 48 to 64 fundamentals.
With the periodic transfer mesh the density correlation there was
0.999863 and the flow correlation was 0.999825. The original values
agree to five decimal places. A one-cell offset on the coarser grid
gave about 0.716 in both cases. This large-scale agreement does not
constrain the local difference in the level-12 gas field.

For the next zoom from the 512³ catalogue, use a full periodic level 9
for density convolution and check the registered field again. A paired
QUMOND calculation still needs its own transfer, normalization and
confirmation of matching noise and masks. The present experiment
neither measures the redshift-zero RAR nor establishes a common
nonlinear descendant.

## Initial mass and evolved force resolution

[Grammar 1794435](results/dwarf_plan_1794435/plan.json) recovered the
observed radial intervals where available in the coarse sample. The
forecast for 973 is 4.964 GiB of noise and 2.919 GiB of GRAFIC data.
The noise estimate agrees with the measured file sizes. The same
calculation predicts 293.1 GiB in total for the elongated region of
1059. Both regions have over two million mass equivalents at level 12.
They have different costs and neither count measures the final
particle population.

| Galaxy | Smallest sampled radial interval (kpc) | AMR level for 2 cells | For 4 cells | For 8 cells |
|---|---:|---:|---:|---:|
| DDO 47 | 0.378 | 18 | 19 | 20 |
| DDO 52 | 1.798 | 16 | 17 | 18 |
| DDO 133 | 0.187 | 19 | 20 | 21 |
| DDO 154 | 0.588 | 17 | 18 | 19 |

These levels use a 25 h⁻¹ Mpc box at z = 0. The sampling ratios
are examples, not resolution requirements. Gas beams can correlate
neighbouring measurements. An AMR ceiling alone does not determine
the local cell width. Test the actual acceleration across these radii
at multiple resolutions, with final membership and contamination
measurements. Job 1794441 follows screen 1779023 and reports the same
geometry and cost for the fine parent without changing any mass rank.

## Comparing two models at a common primordial amplitude

The periodic test above established the noise registration. Its
ΛCDM run used the older amplitude and velocity conversion. We now
use [the normalization at z = 99](results/peak_reference_ic_1781020/)
for both branches. We take only the transfer tables and background
parameters from that calculation. The 25 h⁻¹ Mpc geometry and all
four noise files come from 1794390. The initial spectrum has
A_s = 2.1 × 10⁻⁹ at 0.05 Mpc⁻¹ and n_s = 0.965. The explicit MUSIC
power normalization is 3.14114237836 × 10⁻¹¹. We use aH/h to convert
the velocity divergence in each transfer table.

| Initial model | Ω_m | Ω_b | aH/h in km s⁻¹ per h⁻¹ Mpc |
|---|---:|---:|---:|
| ΛCDM | 0.315 | 0.0493017 | 569.40428 |
| Baryons for QUMOND | 0.0493017 | 0.0493017 | 241.91568 |

Both backgrounds have a cosmological constant. The baryon-only
initial conditions use GR before the proposed switch to QUMOND.
The comparison includes different linear growth histories. A change
in an initial field cannot be attributed to the subsequent force law.

Jobs 1794488 and 1794489 stopped when the configuration reader tried
to open a path string as a file object. Neither started MUSIC. We
corrected the reader and checked both configurations. Grammar jobs
1794492 and 1794493 use revision f6be735c and lagMUSIC fb3cd8c.
The directories under /gpfs/kjhan/RAR_QUMOND/initial_conditions are
g973_pair_q_1794492 and g973_pair_l_1794493. Each has its own noise
copies and a 16 GiB budget. These runs generate initial conditions
only. No RAMSES dump or backup is scheduled.

### Independent check on the original ΛCDM calculation

[Grammar 1794511](results/g973_audit_1794511/bands.json) used the
translated 512³ noise to predict the large-scale modes of 1794390.
We transposed the noise to GRAFIC order and accounted for the shift
between the centres of level-9 and level-8 cells. The shift of the
zoom itself is already present in the noise. We compared the gas
contrast and the negative divergences of the gas velocity, CDM
displacement and CDM velocity with their signed transfer functions.
The seven spherical shells span 1 ≤ kL/(2π) < 64. We weighted each
independent Fourier coefficient by its multiplicity in the full cube.

In the outermost shell the correlation was 0.999989 for gas density
and 0.999825 for each vector divergence. This tests the sign and
registration of resolved long waves. The coarse output includes
restriction and multilevel field solves, so the unigrid error bound
does not apply here.

### Group 973 is underdense in the baryon-only initial conditions

The [baryon-only run](results/g973_pair_q_1794492/) took 6 min 24 s
and the [ΛCDM run](results/g973_pair_l_1794493/) took 11 min 6 s.
All four noise digests match between the two runs and the periodic
control. Both logs report the expected power and velocity factors.
The two initial conditions have the same origin and the same
refinement tags at each level. In the baryon-only branch the gas-only
writer uses the single-fluid path. It wrote gas density and three
velocity components, with no CDM displacement or velocity files.
The passive field in these raw files copies the mask. It must not
be interpreted as an initial metallicity.

[Grammar 1794517](results/g973_audit_1794517/grids.json) found
14,863,032 marked level-12 cells. All 4,050,944 children of the 989
traced cells lie in that mask. Both periodic gas contrasts average
to zero within the output rounding bound. Across all levels the minimum
density in units of the mean was 0.999599 for the baryon-only gas and
0.505687 for ΛCDM. In the trace, the [centred rms](results/g973_audit_1794517/locations.json)
of the ΛCDM contrast grew by a factor 1.01932243 relative to 1794390.
The gas velocity rms grew by 1.03413448. These changes agree with
the calibration on the uniform mesh.

[Grammar 1794547](results/g973_ranks_1794547/ranks.json) moved the same
989-cell aperture to every integer translation of the periodic 256³
grid. A direct average at three translations checked the orientation
of the FFT correlation. The velocity diagnostic uses a centred
difference in comoving coordinates. Positive convergence means inflow.

| Model | Mean gas contrast | Density percentile | Mean −∇·v (km s⁻¹ per h⁻¹ Mpc) | Convergence percentile |
|---|---:|---:|---:|---:|
| ΛCDM | +0.013142 | 68.49 | +9.6425 | 68.83 |
| Baryons for QUMOND | −0.00035087 | 1.13 | −0.07698 | 1.13 |

The level-12 means of the contrast agree with the level-8 aperture
values to within 2 × 10⁻¹⁰. Overlapping translations share most of
their cells. The ranks describe this volume and do not yield independent
trials or a probability of forming a galaxy. The two ranks in the
baryon-only model probe nearly the same large-scale fluctuation.
Group 973 samples an initial gas deficit there. Keep it as a technical
control. For a paired galaxy search, check the two gas fields at the
target before allocating time to evolution and report the selection
rule, including any bias from conditioning on both models.

### The large-scale gas flow and the weak short waves

[The signed comparison](results/g973_audit_1794517/bands.json)
finds a correlation of at least 0.99924 for the baryon-only gas
contrast in each of the seven shells. The velocity divergence behaves
differently. Its correlation drops from 0.99999995 in the first shell
to 0.179 for 4 ≤ kL/(2π) < 8 and 0.00133 for 48 ≤ kL/(2π) < 64.
The last shell has 5.41 × 10⁵ times the predicted divergence power.
This discrepancy precludes a claim of accurate short-wave velocities.

[Grammar 1794637](results/g973_weight_1794637/weight.json) reconstructed
each velocity component from the signed gas transfer and computed
the rms of the difference relative to the predicted rms. We checked
the total velocity variance by adding the Fourier power inside the
band to the real-space variance outside it. Here the divergence uses
the Fourier derivative, restricted to 1 ≤ kL/(2π) < 64.

| Model | Predicted velocity rms (km/s) | Velocity difference rms (km/s) | Relative velocity error | Relative divergence error |
|---|---:|---:|---:|---:|
| ΛCDM | 32.0620 | 0.04304 | 0.134% | 1.392% |
| Baryons for QUMOND | 0.143106 | 0.0000838 | 0.0586% | 0.686% |

The first shell alone contributes 99.9984% of the predicted divergence
power for the baryon-only seed in this band. The measured mean convergence
in the trace is −0.076987 versus −0.077003 predicted, in km s⁻¹ per
h⁻¹ Mpc. The independent transfer prediction thus reproduces the outflow.
The result depends heavily on the few longest waves in this small box.
It cannot establish the abundance of QUMOND galaxies. Resolving the
weak modes would require a comparison against a uniform calculation
at the same box size and a test of the multilevel solver.
