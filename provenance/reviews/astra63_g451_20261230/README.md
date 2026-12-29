# Can gas collapse in time to form observable galaxies?

## Astra 6.3 follow-up for Paper IV, 30 December 2026

Astra reviewed a numerical briefing on Group 451 and the new
[transfer calculation](../../results/g451_transfer_1890674/). The
reviewer could not open the original files. The advice below concerns
research design. No journal editor has assessed the work.

At redshift 99, waves at least 3.125 comoving Mpc/h long reproduce the
initial QUMOND gas field in Group 451 to a relative rms difference of
0.0303 per cent after subtraction of the regional mean. A separate
ensemble calculation gives a 16.2 per cent change relative to the tiny
residual left after subtracting local means and gradients when the
transfer table changes. Neither measurement tells us whether weak
short waves determine the onset of collapse.

## First control recommended by Astra

Compare two QUMOND zooms using the extended transfer table. Use
the full spectrum in one and remove wavelengths below 3.125 comoving
Mpc/h in the other. Apply the same spectral cut to density, displacement
and velocity before generating the nested grids. Preserve the complex
coefficients of the long waves. Hold expansion, gravity, gas physics,
boundary conditions and numerical settings fixed within each pair.
Repeat the pair at a second resolution.

The earlier experiments in Paper IV compare the early response of
gas and gravity to a spectral cutoff. Follow the proposed zooms to
the first persistent, gravitationally bound gas concentration and
compare the location and time of onset. Agreement across both spectra
and resolutions would support growth from long waves. A shift with
resolution would warrant checking numerical fragmentation. A stable
difference between spectra would motivate measuring sensitivity to
the initial small-scale power. The comparison alone cannot isolate
the effect of changing the gravity law.

## Decision before running the control

Define a common binding and persistence criterion, centre matching
tolerance and output cadence before examining the collapse times.
Measure the actual density and velocity spectra after the initial
conditions pass through the zoom generator. Check for short waves
introduced by interpolation or refinement. Mark peaks outside the
resolved volume as inconclusive. The control remains a proposal.
No new zoom has been submitted for the test.

## From first collapse to the RAR

The [earlier recommendation](../astra63_paper4_20261229/) to count
observable discs before comparing the radial acceleration relation
still applies. Group 451 samples a single region selected in the
Lambda CDM parent. The lack of stars at redshift 58.83 in both zooms
or at 48.98 in QUMOND cannot establish a failure of galaxy formation.

If galaxies remain absent at the redshifts covered by surveys, Astra
suggests varying the short-wave amplitude in independent regions to
constrain the minimum power needed to match early galaxy abundances.
Such a test needs a population selection function, a survey detection
model and convergence checks. Any bound would apply only to the
adopted phenomenological cosmology.
