# Disc formation and sample selection in Paper IV

Research assessment on 29 December 2026. The manuscript at Overleaf
revision f22b442 reports the first three matched epochs. The fourth
QUMOND output is available independently. The recommendations below
do not change the target list, the running simulations or the manuscript
title.

## Scientific question

How often does an initial region produce an observable rotating disc
in each cosmology? Among the discs, how much does selection change the
inferred radial acceleration relation (RAR)? The first question
determines the population available for the second. A difference in
the number of observable discs could persist even if selected discs
follow similar relations. Both outcomes require a defined denominator.

We asked Astra 6.3 for an independent assessment of the direction.
The reviewer used the supplied numerical summary because local file
access failed. The reviewer recommended testing for exclusion of
collapsing gas by the zoom boundaries and the stellar birth criteria,
then counting discs before studying an apparent change in the RAR with
redshift. We checked the source, manuscript and measurement archives
separately. The evaluation is internal advice.

## Evidence so far

The two G451 zooms share the same initial white noise. Yet the gas
density contrasts in the 2,015 selected parent cells already differ
at redshift 99. On the finest initial grid the [correlation](../../results/g451_trace_ic_models_1802002/)
is 0.00442 and the ratio of rms amplitudes is 0.00019026. The
ΛCDM parent selected the region. The volumes start overdense in
ΛCDM and underdense in baryon-only QUMOND. By redshift 58.83,
the [gas mass](../../results/g451_region_history_1860287/) changed
by +1.38% and −0.183% at fixed comoving coordinates. The elapsed
times differ by a factor of about 2.5. All 2,015 cells belong to
one correlated environment. Neither zoom contains a stellar disc.

At redshift 48.982 the [QUMOND output](../../results/g451_pair_update_1880119/)
still contains no stars. The ring velocities show no rotational
support. A separate [parent simulation](../../tagged_patch_z9_2026-12-21.md)
selected a QUMOND peak and found little spatial overlap of the
traced gas by redshift nine. The parent cells span about 58 proper
kpc. The two selections motivate a test of galaxy correspondence.
Neither provides a count of matched galaxies.

## Tests in order of priority

1. **Check the zoom selection.** The [production code](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/amr_parameters.jaehyun.f90#L933-L956)
   uses the gas tracer for both early refinement and stellar births.
   Count gas passing the density and temperature cuts throughout the
   box. Separate the event mass, tracer and level cuts. Record the
   gas peaks and fluxes relative to the traced region. At the onset
   of collapse, repeat the decisive interval with a wider refined
   volume. The existing grid alone cannot exclude unresolved collapse
   outside the mask.
2. **Identify each galaxy independently.** Use common redshift for
   observational comparisons. Compare growth at common elapsed
   proper time as a separate diagnostic. Record the traced mass
   reaching each candidate and the fraction of candidate mass from
   the initial region. Report ambiguous matches, fragmentation, and
   candidates leaving the resolved volume separately from physical
   failure to form a disc. Test the reverse selection in a QUMOND
   parent before generalizing beyond ΛCDM-selected targets.
3. **Define usable discs before inspecting the RAR.** Resolve the
   stellar centre, the rotation axis, and a contiguous radial range.
   Check how ordered rotation compares with radial motions and
   azimuthal dispersion. Require a stable radial force at the radii
   used in the fit under changes of resolution and mesh placement.
   Report particle and cell counts inside each galaxy. The million
   particle target alone cannot demonstrate force convergence. Apply
   the same angular resolution, sensitivity and kinematic quality cuts
   to both sets of mock observations.
4. **Measure the effect of selection.** Report the fraction of resolved
   regions producing a disc, the fraction entering a survey, and the
   RAR in the accepted sample. Split the analysis by the parent used
   for selection. Compare the paired sample with independently selected
   galaxies over the common range of baryonic properties. Use galaxies
   and independent simulation volumes as sampling units. Propagate
   correlations across radii, orientations and times. The six proposed
   targets in one parent are a pilot for the size of the effect.

## A test against data

In each galaxy measure the simulated radial field, the intrinsic gas
rotation speed squared divided by radius, and the acceleration recovered
from mock observations. Generate projected velocity data with finite
angular and spectral resolution, pressure support and the survey
selection. Keep the intrinsic and inferred baryon profiles separate.
Use common radial coverage in physical units where possible. Account
for the distances adopted by the observational analysis when comparing
cosmologies.

Fit the empirical RAR at each stage over common baryonic accelerations.
The QUMOND input acceleration is fixed. The [field equation](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/qumond_composite.f90#L602-L644)
uses a different function from the exponential RAR fit in Section 5.
Even a fixed input can yield a changing fitted scale if the sampled
accelerations change. Fit the same reference fields with both functions
before interpreting any evolution.

Compare the recovered evolution with the [79 intermediate-redshift
galaxies from MUSE-DARK III](https://arxiv.org/abs/2604.22613) and
the [130 nearby H I-selected galaxies from MIGHTEE and LADUMA](https://doi.org/10.1093/mnras/stag2290)
only where the selection and mass ranges overlap. The surveys use
different tracers. Subtracting two published accelerations would mix
changes in galaxy populations with changes in the observing method.

## Publication decision

[Nature Astronomy's editorial](https://www.nature.com/articles/s41550-024-02379-5)
emphasizes the scientific advance, the strength of the evidence, and
the breadth of interest. [Cosmological hydrodynamics with MOND and
sterile neutrinos](https://arxiv.org/abs/2305.05696) and [RAR predictions
from ΛCDM zooms](https://arxiv.org/abs/2307.09507) already exist.
Paper IV can predict the probability of observing a rotating disc in
each model and quantify how disc selection changes the inferred RAR.

Consider a submission if independent regions reproduce the prediction
and the result survives changes in resolution, initial spectra,
refinement volume, feedback, and survey selection. Compare against
independent observations. If wider refinement restores missing galaxies,
report the numerical bias. If the difference follows the chosen initial
spectra, limit the conclusion to the prescribed cosmologies. Isolating
the force law requires a separate calculation with identical gas density,
velocity, thermal fields and expansion history. A Newtonian gas-only
control cannot serve as ΛCDM.

BIMOND currently supplies a prescribed-source test. Reserve a title
claiming three cosmological RAR samples for the stage when all three
have validated initial conditions, evolved galaxies and measured profiles.
Keep the gravity solver tests and implementation history in Methods or
the supporting archive. The main text should present a single measurable
prediction and its limitations.
