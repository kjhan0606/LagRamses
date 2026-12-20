# What do waves longer than 25 h⁻¹ Mpc contribute to early gas growth?

The [dwarf comparison](dwarf_gas_2026-12-20.md) suggested that a
small periodic box can change even the sign of the initial gas
contrast in the baryon-only seed. The experiment here removes long
waves before evolution in an existing 100 h⁻¹ Mpc volume. Within each
model we fix the cell size, periodic boundary, background, shorter
waves and executable. We do not compare two boxes with different
random phases. A filtered 100 h⁻¹ Mpc box still samples more
wavevectors than a periodic 25 h⁻¹ Mpc box.

## Paired initial conditions

Grammar [1794801](results/peak_short_ic_1794801/fields.json) started
from [the calibrated pair](results/peak_reference_ic_1781020/).
We zeroed the 250 nonzero Fourier wavevectors with kL/(2π) < 4.
Wavelengths of exactly 25 h⁻¹ Mpc remain. The filter acts on gas
contrast and peculiar velocity in both branches, and on CDM
displacement and velocity in ΛCDM. We used the original primordial
abundance fields. No rescaling restores the removed variance.

| Gas contrast at z = 99 | Original rms | Filtered rms |
|---|---:|---:|
| ΛCDM | 0.0432461 | 0.0425794 |
| Baryons for QUMOND | 0.00081929 | 0.00006393 |

All fourteen fields passed a read-back check against their rounded
values. An independent calculation used the original Gaussian seed
and signed density and velocity transfers. For 4 ≤ kL/(2π) < 64,
the largest relative rms difference was 1.46 × 10⁻⁶. The baryon-only
transfer uses GR at z = 99. The experiment cannot isolate a change of
gravity across branches because the two backgrounds, mass contents
and transfers differ.

## Run record

[QUMOND 1794825](results/peak_short_1794801_q_gate/summary.json)
and [ΛCDM 1794826](results/peak_short_1794801_l_gate/summary.json)
passed two steps with no dumps. Both have 256³ gas cells. The ΛCDM
run also tracks 256³ CDM particles. The largest QUMOND relative
gravity residual was 5.49 × 10⁻¹⁴. Both tests checked finite positive
internal energy after gravity work, gas and particle inventories,
the baryon fraction in the header and the Poisson solver.

The effective namelists are in
`/gpfs/kjhan/RAR_QUMOND/runs/peak_short_1794801_{q,l}_{gate,epoch}/effective.nml`.
Their [digests](results/peak_short_ic_1794801/staged.sha256) were
checked before launch. All four have noutput = 1, tout = 10¹⁰⁰ and
foutput = fbackup = 10⁹. The two-step runs use aout = 1.1.
Jobs 1794833 (QUMOND, 16 ranks) and 1794834 (ΛCDM, 8 ranks)
request a single HDF5 output each, about 3.4 and 5.2 GiB.
The QUMOND run stops at the first crossing of a = 0.020.
The ΛCDM run targets a = 0.02000715729523397. Both must reach
the same scale factor within relative tolerance 10⁻¹⁰. Each run
has a 10 GiB allowance. The filesystem reported 121 TiB available.

The uniform early-time calculation uses cooling, heating, metal
transport and stellar enrichment with the reference yield tables.
The checks assume no star or black hole population at this epoch.
Sinks, AGN, dust and radiative transfer are off. Production galaxy
simulations will need stellar and AGN feedback. These 100 h⁻¹ Mpc
parents cannot resolve a galactic rotation curve.

## What the original snapshots establish

[Grammar 1794839](results/peak_short_compare_1794839/sites.csv)
reproduced all 48 entries for the six fixed pilot sites, two models
and four radii in [the earlier comparison](results/peak_reference_aperture_evolution_1790291/).
For each model we formed the change of gas density contrast at fixed
comoving coordinates between z = 99 and z = 48.98. We split that
change into wavelengths above 25 h⁻¹ Mpc and the remainder.
The following entries are sphere averages over 33 cells within
0.78125 h⁻¹ Mpc. Positive values mean a net gain of gas inside the sphere.

| Initial peak | Evolution | Total change | Long waves in the change | Remaining change |
|---|---|---:|---:|---:|
| ΛCDM (l_PP) | ΛCDM | +0.078317 | −0.002954 | +0.081270 |
| ΛCDM (l_PP) | QUMOND | +0.004021 | +0.004549 | −0.000528 |
| Baryons (q_PP) | ΛCDM | +0.046385 | +0.002505 | +0.043880 |
| Baryons (q_PP) | QUMOND | +0.004898 | +0.002190 | +0.002708 |

The QUMOND gas mass rose at both sites. At the ΛCDM peak the long
component exceeds the entire increase. Across the 8,192 random
centres the long component and total change have the same sign
in [93.95 per cent](results/peak_short_compare_1794839/stats.json)
of the smallest spheres for QUMOND and 59.64 per cent for ΛCDM.
These overlapping apertures share a single realization. Advection
across their boundaries can change the mass without forming a bound
object. Both sites were chosen with positive initial compression
in the two models.

## Test of the initial long modes

Filtering the evolved change identifies where the power lies.
Long waves can also generate shorter waves through nonlinear
evolution. To measure the dependence on the initial long waves,
job 1794848 waits for both filtered runs to exit successfully. It
will compare the change from each run's own starting field against
the corresponding original change. It will also compare their short
components directly and measure the growth of new long waves in the
filtered runs. The same sites, radii and random centres enter both.
The two calibrated reference snapshots are 1781089 and 1781202.
The procedure checks their configuration, hashes and registered
scale factor. The [analysis script](tools/peak_short_compare.py)
reports Fourier intervals closed at the lower edge and open at
the upper edge.

No result above uses the new endpoints. The contrast between the
models does not establish a change to the RAR. That requires
galaxies, resolved accelerations and a comparison with observations.

## What changes when only gravity changes?

For each set of initial conditions, we evolved a Newtonian gas control
(N) alongside QUMOND (Q). They share the baryon-only transfer,
background expansion, gas fields, executable and stellar tables.
Only `use_mond` changes in the namelist. The ΛCDM run (L) has
a separate transfer, background and live CDM. It provides a reference
for the size of the difference between Q and N.

The [initial accelerations](results/peak_short_law_1794877/initial_force.csv)
come from the first force evaluation at z = 99 before the gas moves.
Each value is the volume rms in code units on the uniform mesh.

| Initial spectrum | Q | N | rms(Q) / rms(N) | Q and N jobs |
|---|---:|---:|---:|---|
| Full | 6.29281 × 10⁻⁷ | 6.92343 × 10⁻⁸ | 9.089 | 1781075, 1790980 |
| λ ≤ 25 h⁻¹ Mpc | 9.21871 × 10⁻⁸ | 1.66676 × 10⁻⁹ | 55.309 | 1794825, 1794865 |

Both accelerations fall when we remove long waves. The Newtonian
value falls more sharply, so the ratio rises. This ratio of rms
values cannot measure the mean local enhancement or isolate the
external field effect. The filter changes both density and velocity.

### Full spectrum at z = 48.982

[Job 1794877](results/peak_short_law_1794877/gravity.csv) reproduced
the [ten original measurements and six sites](results/peak_parent_gravity_gap_1791018/).
Q and N took 621 steps to a = 0.02000715729523397.
For each field X we measured the change in squared distance to L
when switching from N to Q,

G = 1 − ‖X_L − X_Q‖² / ‖X_L − X_N‖².

Each norm includes the complex Fourier coefficients at the final
epoch, with the multiplicity of each mode. Positive G means closer
agreement with L. Compression is minus the comoving divergence of
the peculiar velocity. The intervals use n = kL_box/(2π).

| Interval | G for gas density contrast | G for compression |
|---|---:|---:|
| 1 ≤ n < 4 | +15.96% | +21.83% |
| 4 ≤ n < 8 | −0.94% | −1.59% |
| 4 ≤ n < 32 | −0.193% | −0.352% |
| 1 ≤ n < 32 | +1.18% | +1.63% |

The improvement over 1 ≤ n < 32 comes from wavelengths above
25 h⁻¹ Mpc. For a local check, we subtracted the mean gas contrast
in the shell at 2 < r ≤ 4 cells (224 cells) from the mean within
2 cells (33 cells). Across 8,192 random centres, G for this difference
was −0.00427%. These regions overlap and sample a single volume.
The comparison measures early structure in gas. It cannot establish
whether galaxies in either model follow the observed RAR.

### Filtered control and paired analysis

[Newtonian job 1794865](results/peak_short_1794801_n_gate/summary.json)
passed two steps with a maximum relative gravity residual of
5.17 × 10⁻¹⁴ and no snapshot. The two effective namelists are at
`/gpfs/kjhan/RAR_QUMOND/runs/peak_short_1794801_n_{gate,epoch}/effective.nml`.
Their SHA-256 values in that order are
`7345782d2b8626655c35095f141096ccfbe151d962aa4eb464690a84b1fb6480`
and `6d0aca84f0e4c208d638cb98f561baf5f8572c2c354ddd48acacf947dd0b5acd`.
Job 1794872 uses the QUMOND output schedule with 16 ranks and
one expected 3.4 GiB snapshot within a 10 GiB allowance.

[Analysis 1794887](tools/peak_short_law.py) depends on successful
completion of 1794833, 1794834 and 1794872. For each band and the
local measurement it compares Q − N in the full and filtered runs.
The statistic `difference_over_full` divides the norm of the difference
between these two responses by the norm of the full response.
It can exceed unity. Applying the same calculation to two copies
of the full response gave zero in every interval. The filtered
endpoints are pending.

## Growth after removing the initial long waves

All three filtered runs reached a = 0.020007157295234 to the quoted
precision. [QUMOND 1794833](results/peak_short_1794801_q_epoch/summary.json)
and [Newtonian baryons 1794872](results/peak_short_1794801_n_epoch/summary.json)
each took 621 steps. [ΛCDM 1794834](results/peak_short_1794801_l_epoch/summary.json)
took 111. The peak relative gravity residuals were 5.49 × 10⁻¹⁴
and 5.17 × 10⁻¹⁴ in the two baryonic calculations. Small solver
residuals alone do not establish convergence of the nonlinear response.

[Job 1794848](results/peak_short_compare_1794848/stats.json) compared
gas growth Δδ = δ(final) − δ(initial), using each run's own initial
field. The correlation uses the real part of the Fourier inner product
divided by the product of the two norms. It tests whether growth
occurred at the same positions in the box. The two columns of rms
amplitudes in each model refer to the same band before and after
removing n < 4 from the initial conditions. The zero mode is unchanged.

| n | Q full | Q filtered | Q correlation | ΛCDM full | ΛCDM filtered | ΛCDM correlation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [4,8) | 0.001303 | 0.003956 | 0.280 | 0.013046 | 0.013031 | 0.998 |
| [8,16) | 0.000711 | 0.001671 | −0.008 | 0.017441 | 0.017421 | 0.992 |
| [16,32) | 0.000419 | 0.001444 | 0.003 | 0.022286 | 0.022307 | 0.970 |
| [32,64) | 0.000233 | 0.001083 | −0.002 | 0.026023 | 0.026268 | 0.875 |

The two preselected [locations](results/peak_short_compare_1794848/sites.csv)
respond differently. In the 0.78125 h⁻¹ Mpc sphere at l_PP the QUMOND
increase in density contrast falls from 0.00402 to 0.00150. At q_PP
it rises from 0.00490 to 0.02202. Neither fixed coordinate identifies
a descendant halo.

[Job 1794887](results/peak_short_law_1794887/interaction.csv) isolates
the contribution of changing gravity within the baryonic initial
conditions. For 4 ≤ n < 32 the rms change of the final density contrast
under the filter is 0.004477 in Q and 0.000001584 in N. The difference
of the two responses has rms 0.004477. Equivalently the Q − N signal
has rms 0.001528 in the original run and 0.004476 in the filtered run,
with correlation 0.170. The change in this signal has 2.93 times the
original norm. These ratios compare fields, not powers. Despite the
larger Q − N signal, [G](results/peak_short_law_1794887/gravity.csv)
changes from −0.193% to −1.935% in this band. Removing long waves does
not bring this prediction closer to the corresponding ΛCDM field.

These calculations show a sensitivity of early gas growth to the long
waves supplied by the parent volume. Filtering both density and velocity
also changes bulk advection and the local gravitational environment.
This does not isolate the MOND external field effect. One realization
at one mesh spacing cannot distinguish physical mode coupling from
sensitivity to numerical perturbations. Keep the parent long waves
in zoom initial conditions. Test the sensitivity at fixed phases with
changes in numerical resolution before extrapolating to other boxes.
No disc or rotation curve has been measured at this epoch.

The [growth comparison from 1795553](results/peak_short_plot_1795553/growth.pdf)
shows the ratio of the rms growth amplitudes and their correlation.
Horizontal bars delimit the Fourier bands. Each symbol denotes one
band in a single realization. We verified that the two norms and
their correlation reproduce the norm of the difference in every
band. The bands nearest the grid scale are particularly susceptible
to discretization.

## The first QUMOND solve already generates short waves

We measured the additional source in the second Poisson solve at
z = 99. We express it as a density contrast by dividing by the same
factor 3 Ωₘ a / 2 as for the baryons. Let F, L and S denote this
source for the full input, for the 250 long modes alone and for the
remaining modes alone. All three calculations use the same periodic
box. The nonlinear equation permits L to have power at n ≥ 4 even
though the input for L has none there. Here n = kLbox/(2π).

Grammar [1795576](results/peak_short_mixing_1795576/checks.json)
reproduced the four initial rms accelerations from lagRamses to
within 2.5 × 10⁻⁸ in relative units. In 4 ≤ n < 32 the relative
change in S from rounding the filtered density to single precision
was 2.3 × 10⁻⁹. Velocities do not enter this initial solve.

| n | corr(F,L) | corr(F,S) | rms(F − L) / rms(S) |
|---|---:|---:|---:|
| 4–8 | 0.949 | 0.300 | 0.151 |
| 8–16 | 0.985 | −0.008 | 0.148 |
| 16–32 | 0.959 | 0.004 | 0.178 |
| 4–32 | 0.955 | 0.258 | 0.152 |

The [native calculation](results/peak_short_mixing_1795576/response.csv)
uses all input modes on the 256³ mesh. Upper limits are exclusive.
The increment F − L measures the effect of adding the short modes in
the presence of the long modes. Its amplitude is about 15% of that
obtained by solving for the short waves in isolation. F − S − L
has a nonzero projection on both inputs, so the three contributions
cannot be interpreted as independent fractions of the power.

For a [resolution test](results/peak_short_mixing_1795576/convergence.csv)
we limited the input to n < 32 and sampled it on 128³, 256³ and
512³ meshes at a common origin. In the combined band, the norm of
the change in F divided by the finer norm fell from 0.661% to
0.163%. The amplitude ratio in the last column was 0.15152, 0.15163
and 0.15166. This tests the initial periodic source at fixed
bandwidth. The experiment does not test convergence of the evolving
gas or of the forces at refinement boundaries.

## How well does the initial source trace subsequent gas growth?

Grammar [1795611](results/peak_short_projection_1795611/projection.csv)
read four snapshots at a = 0.020007157295234 (z ≃ 48.98). Define D
as the gas contrast in QUMOND minus that in Newtonian gravity for
the same baryons, background, density and velocity at the start.
Dfull and Dcut refer to the unfiltered and filtered runs. The
Newtonian run in this difference contains no CDM. We checked the
axis order of the initial and final fields and reproduced both
norms and their cross-correlation from 1794887. S here uses the
actual filtered file, including rounding.

| n | corr(Dfull,F) | corr(Dfull,L) | corr(Dfull,S) | corr(Dcut,S) |
|---|---:|---:|---:|---:|
| 4–8 | 0.994 | 0.962 | 0.240 | 0.997 |
| 8–16 | 0.986 | 0.972 | −0.010 | 0.989 |
| 16–32 | 0.960 | 0.920 | 0.005 | 0.967 |
| 4–32 | 0.983 | 0.956 | 0.193 | 0.967 |

We used real inner products of Fourier coefficients with the
negative-frequency partners included. In the combined band,
corr(Dcut,L) is 0.00035. The difference Dfull − Dcut correlates
with F − S at 0.956. The short waves in the initial QUMOND source
therefore trace much of the subsequent spatial pattern, including
its change when we remove the long waves. A single amplitude fitted
to F still leaves 18.6% of the rms of Dfull in the residual. The
fitted coefficient increases from 0.768 to 1.174 across the three
bands. A constant rescaling would miss this dependence on scale.

These correlations describe one baryon-only realization with a GR
transfer at z = 99. L is an initial source calculation only. We did
not evolve a long-only box. The correlations do not separate bulk
motion from later changes in the gravitational field. For the paired
zooms, carry the parent modes through the entire periodic volume
and keep the random phases matched across gravity models. The
initial mesh test does not by itself establish the accuracy of
the zoom calculation.
