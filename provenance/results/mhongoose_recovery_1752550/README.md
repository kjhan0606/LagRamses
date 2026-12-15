# Off-grid mass and errors in the extraction centre

Grammar 1752550 finished on grammar013 in 27 s. The [design](../mhongoose_recovery/README.md)
predates the [new M/L 0.6 fields](../mhongoose_midmass_1752499/README.md).
All 8,568 combinations of score, map, frame, model, and aperture position
appear in [the trial table](products/trials.csv.gz). The [summary](products/summary.csv)
reports the worst recovery on each side of each threshold over valid
cases, together with counts of missing and incorrect cases. A missed
measurement never counts as a correct decision. Maps and directions
overlap. The cases are stress tests on the same two galaxies.

The table gives the minimum probability of choosing the input side
of a fixed threshold at centroid rms 1 km/s. The first two columns
use the infrared centre. The final two use every tested direction at
4 arcsec. The halo comparison includes ten settings at the new mass.
The broader comparison has separate weights and also includes the
local RAR and the symmetric velocity curve. Both frames enter.

| Galaxy | Haloes | All controls | Haloes at 4 arcsec | All controls at 4 arcsec |
| --- | ---: | ---: | ---: | ---: |
| NGC 7424 | 0.966 | 0.664 | 0.940 | 0.547 |
| ESO 300-G014 | 0.883 | 0.563 | 0.403 | 0.160 |

The projected Gaussian error has standard deviation equal to the
assumed centroid rms times the square root of wᵀCw. The covariance
matrix C contains the overlap of the elliptical common beam for every
pair of positions. A positive signed distance g gives a correct
decision in the absence of noise. The analytic probability is
Φ(g / σ_score). The simulation draws the scalar projected noise and
the six independent uniform phases for each of 4,096 replicates per
valid case. The noise-only counts check the analytic expression. A
second count uses the same noise with an m=1 amplitude of 2 km/s for
each component and band. At the infrared centre, the lowest fractions
with streaming for the halo score are 0.964 and 0.845, respectively.
Monte Carlo minima include sampling variation.

All NGC 7424 comparisons through 4 arcsec have coverage and the correct
noiseless sign. For ESO 300-G014 the broader score first gives a wrong
sign at 0.5 arcsec on the tested grid. At 2 arcsec one map and direction
lack coverage. At 4 arcsec five of 352 halo cases give a wrong sign.
For extraction at the published ring centre the NGC 7424 halo score
retains only 0.554 minimum recovery. ESO 300-G014 loses one map.
The injected displacement changes the extraction apertures while the
emitter motions still refer to the photometric centre. Moving the
physical centre and recomputing the force projection is a different
test with [no common score](../mhongoose_transfer_1752407/README.md).

For the centred halo score the largest fraction of the absolute
aperture weights supplied by emitters outside the DC14 fit interval
reaches 0.164 and 0.182, respectively. The fractions quantify
exposure to extrapolation and do not measure a force error. The
assumed noise, phases, and geometry provide conditional probabilities
only. No measured velocity enters. No galaxy changes eligibility.
