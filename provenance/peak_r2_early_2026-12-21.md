# Gas near the second peak at the first common output

We use the [wide initial region](peak_r2_zoom_2026-12-21.md) and
the executables that passed the [startup tests](peak_r2_first_2026-12-21.md).
The peak was selected in the QUMOND parent at z ≈ 9. At z = 99 the
two calculations use common phases, different transfer functions
and different expansion histories. QUMOND uses the baryonic matter
content and a phenomenological Λ background.

## Execution

[Revision e94c8b34](tools/peak_r2_early.sh) enables the clock and
thermal sums in both models. We preserve gas physics, stellar
sources, metal enrichment, black hole and AGN settings from the
initial check. Dust and radiation transport are off. These very
early outputs cannot test the feedback cycle of a galaxy.

| Grammar job | MPI ranks | Output condition | Expected volume |
|---|---:|---|---:|
| QUMOND 1799678 | 16 | step 8, dt = 0.0425 in code units | 5–7 GiB |
| ΛCDM 1799679 | 8 | a = 0.01007596192292711 | 7–10 GiB |

Both use noutput = 1, tout = 10¹⁰⁰ and fbackup = 10⁹. QUMOND has
aout = 1.1, foutput = 8, and a limit of nine steps so the code
can write the step-eight snapshot. ΛCDM uses match_aout, foutput = 10⁹
and a limit of 16 steps. Each run has a two-hour wall limit, a
20 GiB storage allowance and 256 GiB of memory. Available disk
space was 89.9 TB. The audited files were

- `/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_early_q_F4oFS9K6/effective.nml`
- `/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_early_l_GqEnVP52/effective.nml`

[Analysis 1799703](peak_r2_gas_plan_2026-12-21.md) at c37d39ac
requires both jobs to pass their output checks. The apertures
use the same 33, 257 and 7,153 parent cells as the initial map.
They do not follow the gas through the box.

## Initial gas structure

[Grammar 1799709](results/peak_r2_bands_1799709/summary.json)
at 58bd6a20 decomposed the volume-weighted variance on L11 into
the variance of the parent means and the variance added by each
successive subdivision. The 7,153 parent cells contain 3,662,336
fine samples. Averaging each successive group of eight children
reproduced the native GRAFIC inputs with relative rms errors below
2.59 × 10⁻⁷. The [measurement](tools/peak_r2_bands.py) checks
orthogonality by summing the variances to the measured total.

| Field | Centred rms | L8 means | L9 detail | L10 detail | L11 detail |
|---|---:|---:|---:|---:|---:|
| QUMOND δb | 0.00013769 | 99.653% | 0.264% | 0.066% | 0.017% |
| ΛCDM δb | 0.071101 | 28.803% | 15.374% | 21.873% | 33.950% |
| Difference in δb | 0.071082 | 28.766% | 15.382% | 21.885% | 33.968% |
| QUMOND velocity (km/s) | 0.4262 | 99.714% | 0.218% | 0.054% | 0.014% |
| ΛCDM velocity (km/s) | 24.634 | 97.566% | 1.623% | 0.591% | 0.220% |
| Velocity difference (km/s) | 24.419 | 97.530% | 1.647% | 0.600% | 0.223% |

The normalized dot products between the two input fields are 0.137
for density contrast and 0.510 for velocity. They drop to 0.00090
and 0.156 for the L11 details alone. The [QUMOND](results/peak_r2_zoom_1799475/q/work/music.conf)
and [ΛCDM](results/peak_r2_zoom_1799475/l/work/music.conf) configurations
specify the same force_pnorm (3.14114237836 × 10⁻¹¹), spectral index
(0.965) and Gaussian phases. QUMOND uses one fluid and gas-only output.
The two velocity normalizations account for different expansion
histories. See the [parent transfer comparison](peak_transfer_budget_2026-12-21.md).

The common seed does not give two copies of the same density field.
Within parent cells lies 71.23 per cent of the initial variance of
the density difference but only 2.47 per cent of the variance of the
velocity difference. A smooth gradient also contributes to this
within-cell variance. [Grammar 1799725](peak_r2_draw_plan_2026-12-21.md)
at a1f0fd1a changes just the three refinement seeds and repeats
the two initial fields with the same new draw.

## Snapshot checks

[Grammar 1799678](results/peak_r2_early_q_1799678/summary.json)
finished in 10 min 45 s. The output contains 23,033,137 leaf cells
and occupies 5,176,926,800 bytes. Its expansion factor was
0.01007596192292711. The maximum relative residual of the two
Poisson solves was 9.985 × 10⁻¹⁰ or less. At the snapshot the rms
of the peculiar force over the box differed from that of the parent
by 1.41 parts per million. The refinement mask covers only a small
part of the box. Neither test measures force convergence in the
central region or at a refinement boundary.

[Grammar 1799679](results/peak_r2_early_l_1799679/summary.json)
finished in 14 min 21 s. The ΛCDM output occupies 7,837,960,432
bytes. Both runs wrote one HDF5 snapshot and no backup. The
[paired measurement](results/peak_r2_gas_1799703/summary.json)
found one L11 leaf from each model at every selected coordinate.
The physical cell width there was 0.729 kpc at this early epoch.
The code checked all leaves in the box for positive density and
thermal energy. The ranges below cover the entire box.

| Property | QUMOND | ΛCDM |
|---|---:|---:|
| Steps up to output | 8 | 9 |
| Leaf cells | 23,033,137 | 23,978,795 |
| Proper time elapsed (s) | 1.56645 × 10¹³ | 6.19721 × 10¹² |
| Gas density relative to the mean | 0.99739–1.00272 | 0.66734–1.40367 |
| T/μ (K) | 131.533–131.536 | 127.806–185.148 |
| Largest relative error of summed heating per step | 3.06 × 10⁻¹³ or less | 2.08 × 10⁻¹³ or less |

The time ratio of 2.52767 agrees with the independent integration
in the startup test. We now have the local thermal sums on both
meshes. For each level the applied increment agreed with the
heating term within 10⁻⁷. The last row compares the sum across all
levels at each step. It does not use the difference of global
energies that missed the tolerance in the previous test.

## How much did the difference change?

[Grammar 1799703](tools/peak_r2_gas.py) compared the two gas fields
at fixed positions. We centre each field by subtracting its volume
mean inside the aperture. Let D be the QUMOND field minus the ΛCDM
field after centring. We compare the rms of D at the output with
the rms of the residual D(final) − s D(initial). For density contrast
we use s = 1. For peculiar velocity we set s = a(initial)/a(final)
= 0.992461, the decay factor for freely moving particles. The last
two columns give the rms residual divided by the final rms difference.
This ratio is an amplitude. The covariance between the reference
and residual is nonzero, so it cannot be read as a variance fraction.

| Radius in L8 cells | L11 positions | Initial rms velocity difference (km/s) | Final rms velocity difference (km/s) | Density residual | Velocity residual |
|---:|---:|---:|---:|---:|---:|
| 2 | 16,896 | 11.360 | 11.403 | 1.052% | 1.157% |
| 4 | 131,584 | 15.061 | 15.118 | 1.028% | 1.163% |
| 12 | 3,662,336 | 24.419 | 24.494 | 1.143% | 1.098% |

The velocity columns give the rms norm of a vector difference.
For the widest selection, the residual is 0.2691 km/s. Internal
peculiar velocities in QUMOND grew from 0.426 to 0.506 km/s rms.
In ΛCDM they grew from 24.634 to 24.748 km/s. The QUMOND and ΛCDM
acceleration fields in the same region have rms amplitudes of
5.34 × 10⁻¹² and 4.81 × 10⁻¹¹ m s⁻² after subtracting their means.
The initial fields differ substantially and the durations differ
as well. This comparison cannot isolate a change in the force law.
The gas is far from a galaxy in rotational equilibrium.

## Effect of replacing the three refinement seeds

[Grammar 1799725](results/peak_r2_draw_1799725/summary.json)
completed both independent initializations in 7 min 11 s. We
verified the parent noise byte for byte across the two draws.
The noise on each finer level changed between draws but was
identical between the two models for a given draw. The input
transfer files, force normalization and velocity conversion
factors were unchanged. In the baryon-only table the total and
baryon density columns agree, as do the two velocity columns.
The second pair occupies 5,496,004,954 bytes. It has no evolution.

| Field | Original rms | Repeat rms | Rms of change | Cosine between draws |
|---|---:|---:|---:|---:|
| QUMOND δb | 0.00013769 | 0.00013769 | 2.38 × 10⁻⁹ | 0.99999999985 |
| ΛCDM δb | 0.071101 | 0.071027 | 0.080735 | 0.35465 |
| QUMOND velocity (km/s) | 0.42619 | 0.42619 | 4.76 × 10⁻⁸ | >0.99999999 |
| ΛCDM velocity (km/s) | 24.634 | 24.634 | 2.682 | 0.99407 |

After removing the mean separately in every parent cell, the
density cosines are 0.99999996 and 0.11528 respectively. The
small variations within QUMOND parent cells are highly reproducible
when the refinement noise changes. They need not represent new
independent seeds for collapse. In ΛCDM the density variance
changes little but the locations of the fluctuations change.

The very small QUMOND changes are measurements of stored fields.
In particular, the velocity change is near single-precision
resolution. It cannot calibrate a physical lower limit on power.
The comparison applies to this one repeat and to the baryon-only
GR prescription. It does not establish that a relativistic MOND
transfer would behave the same way. Matching two galaxies will
require evidence that matter from the chosen region reaches
each target, even if the random phases agree at every level.

![Baryon contrast in the two realizations](results/peak_r2_slice_1799732/gas_draw.png)

[PDF](results/peak_r2_slice_1799732/gas_draw.pdf) ·
[Slice statistics](results/peak_r2_slice_1799732/summary.json) ·
[Three-dimensional statistics](results/peak_r2_draw_1799725/summary.json)

[Grammar 1799732](tools/peak_r2_slice.py) at ec93b33f averaged
the eight central L11 planes across one parent cell in the
z direction. Each map shows δb minus the mean over the full
three-dimensional selection in that run. Distances are comoving.
A is the original draw and B is the repeat. The two columns share
the same scale within each row. The limits are ±0.0003 for QUMOND
and ±0.12 for ΛCDM. At most 0.16 and 2.55 per cent of pixels reach
those limits, respectively. The correlations between the slices
are 0.99999999991 and 0.6633. Averaging along the line of sight
changes the correlations relative to the three-dimensional fields.

## Consequences for the zoom

The current baryon-only input generates very little new structure
from fine phases in this patch. A finer mesh alone cannot ensure
that the two models will produce a galaxy from the same material.
Before decreasing the volume, measure both the fraction of gas
supplied by the initial sphere and the fraction of its gas captured
by the peak using the [parent tracers](peak_origin9_2026-12-21.md).
For a test of the force law, compare QUMOND with Newtonian evolution
of the same baryons at fixed background and transfer. This control
has no CDM and cannot replace the cosmological ΛCDM comparison.
