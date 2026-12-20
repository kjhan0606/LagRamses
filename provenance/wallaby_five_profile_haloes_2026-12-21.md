# Gas dispersion and the search for structure in mock H I spectra

## From spherical halo profiles to spatially weighted spectra

[Grammar 1796929](results/rar_p2_hilight_1796929/support.csv) applied
the three FIRE-2 dark mass profiles in the
[halo comparison](wallaby_withheld_haloes_2026-12-21.md) to seven
WALLABY brightness maps. We summed the Newtonian acceleration from
the observed baryons and the spherical field of each simulated halo.
We compared these predictions with the same QUMOND solutions and
NFW prescription as in the [six-field test](wallaby_profile_bounds_2026-12-21.md).
The observed spectra and rotation curves remain blind. The baryons
and dark matter in each composite model come from different galaxies.

For every distance draw we required stellar mass agreement within
0.3 dex with the individual donor, radii within 0.01 to 20 kpc,
positive squared streaming speeds and coverage in the spectral
window. The original library already selected valid QUMOND and NFW
predictions. The template, calibration and evaluation samples each
need at least 40 draws. Twelve of 42 combinations met these conditions.
J123636, J124433 and J124531 supplied five, four and three comparisons,
respectively. The two mass priors and halo selections can share draws.
Each galaxy has its own selection, so we do not pool the percentages.

The five distributions of H I within a beam use the radial profile,
four updates that preserve annular flux, eight unrestricted updates,
and one update of each type. All give the same integrated intensity
in each measured pixel. We verified the QUMOND projections for all
five against the earlier library to within 7.2 × 10⁻¹⁴ in absolute
units. The changes in emissivity only affect the spectral weights.
They leave the gravitational source and pressure gradient unchanged.

[Grammar 1796943](results/rar_p2_hitransfer_1796943/rates.csv)
compared three experiments on identical draws. The first used NFW
in both the injected pair and the templates. The second replaced
NFW by the simulated halo in the injection. The third used this
same simulated halo for both. The third is an internal control.
The second tests sensitivity to an omitted halo. The donor mass
and speed cuts also apply to the NFW training draws.

Each fit averages the first three emissivities, both rotation signs
and all training draws. For each of the two injected labels we use
the largest score over the first three emissivities for each smooth
calibration draw. The score compares the physical and smooth pairs
at equal label weights. The larger of the two order statistics at
rank ceil[0.95(n+1)] sets the threshold. Stable detections require
strict exceedance under all five emissivities. A false alarm requires
exceedance for at least one of the five smooth injections. The final
two profiles are outside calibration.

The smooth pair preserves the geometric mean of the pressure-corrected
speeds. Its log ratio is quadratic in radius. Changing the dark
profile therefore changes **both** smooth curves, including the one
labelled Q. The physical QUMOND prediction stays fixed. A positive
test on a smooth FIRE injection measures sensitivity to changing the
reference pair. It cannot establish a feature in a real galaxy.

## Where does the pressure cut act?

For constant gas velocity dispersion we use the sum of the circular
speed squared and the product of the dispersion squared with the
logarithmic slope of gas surface density. A nonpositive value anywhere
on the emission grid fails the original streaming model.
[Grammar 1796954](results/rar_p2_hisupport_1796954/exclusions.csv)
reproduced all failed draws and the exact surviving indices. In J124531
under the constant SFR prior, the m11i cut removes 1088 of 1779 draws.
The m11e cut removes 1234 of 1999. For both profiles the minimum
typically occurs near 0.012 beam radii. For m11i with dispersion
10 km/s the median radius of the minimum is 26 pc. The simulated
dark matter has a softening length of 40 pc. The median affected
fraction of the intrinsic model brightness is 0.053 per cent.
We cannot infer the true gravitational force on this scale.

We also applied the selection to the [original NFW comparison](results/rar_p2_hisupport_1796954/selection.csv)
with one fixed threshold for each field and prior. This isolates
the change in sample composition. For m11i in J124531 the stable
detection rate for physical NFW injections changes from 59/438 to
41/176. The excluded subset contributes 18/262. These are valid
NFW predictions even where the chosen FIRE streaming model fails.
The different percentages cannot be attributed solely to gravity.

## A common inner velocity prescription

[Grammar 1796964](results/rar_p2_hicentre_1796964/counts.csv) used
J124531 under the constant SFR prior and required simultaneous
stellar mass and radial agreement with m11i and m11e. The original
criterion admitted 682 of 1745 draws. Every one had a dispersion of
7 km/s. The other 676 and 387 draws had dispersions of 10 and 13 km/s,
respectively. All counts are conditional on the original input library.

We tested two common inner radii, 100 and 200 pc. We computed the
quadratic approximation outside each radius. For every physical
and smooth speed curve we used the nearest sampled point at or above
that radius to define a linear continuation to zero speed at the
centre. This imposes solid body rotation within the aperture. The
median anchor radii are 127 and 254 pc. The respective apertures
contain a median 0.053 and 0.158 per cent of the model brightness.
Both admit all 1745 draws. This diagnostic changes the unresolved
velocity field without modifying the measured light. It does not
solve the central pressure balance or demonstrate force convergence.

## Does the false alarm survive the change of sample?

[Grammar 1796970](results/rar_p2_hicross_1796970/rates.csv) used
QUMOND and NFW templates for all injections. We kept the original
682 draws for the first three fits. These included 352 training,
157 calibration and 173 test draws. Both continuations also permit
the expanded sample of 877, 440 and 428 draws. The extended sample
changes the training distribution, the threshold and the test cases
together. We recalibrated for each sample and each inner prescription.

Counts below refer to smooth injections. A survey contributes one
count if any of the five emissivities yields a detection.

| Inner prescription | Sample | Tests | NFW pair, Q | m11i pair, Q | NFW pair, halo | m11e pair, halo |
|---|---|---:|---:|---:|---:|---:|
| Original | Initial | 173 | 0 | 28 | 4 | 15 |
| 100 pc | Initial | 173 | 0 | 28 | 4 | 15 |
| 200 pc | Initial | 173 | 0 | 28 | 4 | 16 |
| 100 pc | Expanded | 428 | 14 | 77 | 18 | 56 |
| 200 pc | Expanded | 428 | 14 | 78 | 18 | 57 |

We used 2000 paired bootstrap replicates with independent resampling
of the calibration and test indices. Each replicate recomputed the
threshold but kept the fitted templates fixed. At 100 pc in the
expanded sample the excess for the Q side of the m11i pair is
14.72 percentage points (central 95 per cent interval 9.11–18.23).
For the halo side of m11e the excess is 8.88 points (2.80–12.62).
The opposite side of the m11i pair gives only 4/428 false alarms.
These are selected contrasts on an inspected field. The intervals
describe Monte Carlo variation. They exclude galaxy-to-galaxy
variation and have no correction for the comparisons examined.

Changing the inner prescription on a fixed sample changes these
counts very little. The pressure criterion strongly selects the
dispersion, yet the false alarms survive restoring the two missing
dispersions. The smooth control itself depends on the halo used
to form the speed ratio. A threshold established with one halo
family can fail when the smooth signal comes from another family.

## Can a calibration on other smooth haloes correct the problem?

[Grammar 1796985](results/rar_p2_higuide_1796985/decisions.csv) kept
the physical and smooth QUMOND–NFW templates fixed. It recomputed
the smooth calibration scores for each simulated profile using
the same 440 calibration draws. We took the highest threshold among
the included pairs and both sides of each pair. We verified the
original calibration scores, cutoffs and counts against 1796970.
The omitted halo still enters the joint stellar mass and radius
selection. Its rotation curve contributes no template or threshold
when omitted. The test concerns this restricted set of haloes.

Each count below is out of 428 test draws for the 100 pc continuation.
The first two columns of counts show false alarms on smooth controls.
The last two show stable detections on physical injections.

| Calibration haloes | Threshold | Smooth Q with m11i | Smooth halo with m11e | Physical Q | Physical NFW |
|---|---:|---:|---:|---:|---:|
| NFW | 1.172 | 77 | 56 | 39 | 61 |
| NFW and m11e | 1.585 | 38 | 23 | 17 | 37 |
| NFW and m11i | 1.859 | 23 | 11 | 6 | 28 |
| All three | 1.859 | 23 | 11 | 6 | 28 |

When we omit m11i, its smooth Q control yields 8.88 per cent false
alarms (paired bootstrap interval 4.67–15.19 per cent). When we omit
m11e, its smooth halo control yields 2.57 per cent (0.93–5.84 per cent).
Neither result establishes control at five per cent on a population
of new haloes. Including both produces the same cutoff as including
m11i alone. Stable detections then fall to 1.40 per cent for physical
QUMOND and 6.54 per cent for physical NFW. For the physical m11i
and m11e injections the corresponding counts are both zero. At
200 pc the all-halo cutoff gives 5 and 28 stable detections for
physical QUMOND and NFW, respectively, and the same two false alarm
counts of 23 and 11.

The present local test has little power in this field once calibration
allows for these halo profiles. A larger likelihood ratio from the
full spectra would not resolve this issue. For subsequent analysis,
define a common resolved radius from force convergence and beam
support before fitting the spectra. Test the halo distribution through
independent hydrodynamic observations with self-consistent gas
kinematics. The two continuations here serve only to diagnose the
selection effect. No observed velocity data were used or released.

Scripts, tabulated results and hashes are archived with each job.
The full arrays remain in the corresponding job directories under
`/gpfs/kjhan/RAR_QUMOND/analysis`. The compact manifest records
the locally archived subset. The helper in 1796964 is generated
from the pinned 1796943 scoring source by the archived job script.
