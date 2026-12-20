# Can an independent dark matter halo pass the spectral test?

[Grammar 1796838](results/rar_p2_qspec_1796838/limits.csv) uses the gas and
stellar distributions of WALLABY J124433−021916. We use the same beam,
integrated intensity, Hanning response, pressure term, systemic offset,
rotation sign and noise for each comparison. The first measurement uses
the first velocity moment in each of three annuli. The second adds six
odd functions of velocity per annulus. We also drop the innermost
annulus in a separate test. No target line profile or measured rotation
curve enters this analysis.

We add the unscaled dark matter field of FIRE-2 m11q to the Newtonian
baryonic field of J124433. We use the monopole and three azimuthal means
in planes perpendicular to the short, middle and long axes of the
stellar distribution in m11q. The multipole expansion stops at order 32.
Order 16 gives the same fractions for the three planes in the table
below. This hybrid experiment does not model the joint evolution of the
disc and halo. It uses one donor, one pilot galaxy and fixed geometry.

The [input library](results/rar_p2_screen_1796478/) already requires
valid streaming speeds for QUMOND and NFW. Within each stellar prior
we select draws within 0.3 dex of the donor stellar mass and with all
radii within 20 kpc. We split the original library before applying
these cuts. The templates, calibration and test sets have 399/224/205
draws for constant SFR and 632/333/325 for the formed mass prior.
The donor enters only the test set. Every selected test draw passed
the velocity and bandwidth checks. Recomputed control spectra agree
with the archived projections to within 2.9 × 10⁻¹⁴ in absolute units.

For each gravity model, we average Gaussian likelihoods over the
templates and both signs of rotation. We flag a relative preference
when the ratio of predictive densities reaches ten. For each model
we also rank the absolute log density among calibration draws from
that model. We reject it when (1 + number of calibration scores at
or below the test score)/(1 + calibration size) is at most 0.05.
Both models can fail this check even when their likelihoods differ
by orders of magnitude.

## Results for the matched library

[Grammar 1796850](results/rar_p2_qlines_1796850/summary.csv) verified
the marginal rates and measured their intersection. Percentages use
all test draws for each prior. The final column counts trials satisfying
both of the preceding criteria. The two controls use the same test
indices as the donor.

| Stellar prior | Input | NFW ≥10:1 | Both rejected | Intersection |
|---|---|---:|---:|---:|
| Constant SFR | QUMOND | 0.00 | 4.39 | 0.00 |
| | NFW | 99.02 | 3.90 | 3.41 |
| | Spherical | 96.10 | 20.98 | 19.51 |
| | Short axis | 89.27 | 34.63 | 28.78 |
| | Middle axis | 95.61 | 25.37 | 23.41 |
| | Long axis | 99.02 | 6.83 | 6.83 |
| Formed mass | QUMOND | 0.00 | 2.46 | 0.00 |
| | NFW | 99.69 | 2.77 | 2.77 |
| | Spherical | 98.46 | 57.54 | 56.00 |
| | Short axis | 96.00 | 77.54 | 73.85 |
| | Middle axis | 98.46 | 64.62 | 63.08 |
| | Long axis | 100.00 | 35.69 | 35.69 |

![Relative preference and absolute fit](results/rar_p2_qlines_1796850/comparison.png)

The bars show percentile intervals from 2000 bootstrap replicates.
We resample calibration and test indices independently and pair the
methods within each split. These intervals measure Monte Carlo variation
conditional on fixed templates. They do not sample halo diversity.

With the formed mass prior and short axis, 240 of 325 mock spectra
favour NFW by at least ten to one while failing both checks (73.85%,
95% interval 67.38–81.54%). The [first moments alone](results/rar_p2_qspec_1796838/rates.csv)
give a strong NFW preference in 2.77% and reject both in 4.00%.
Using all 1024 templates instead of matching them to the donor reduces
the spectral rejection rate for both models from 77.54% to 56.31%.
Changing the stellar prior changes which distances qualify, so the
difference across priors cannot be attributed to stellar mass alone.

The spectra reveal departures from a rigid halo prescription. A
relative preference alone would conceal many of them. Before applying
this comparison to observed velocities we should include multiple
independent hydrodynamic haloes and report absolute fit alongside
relative preference. These tests do not select a gravity law.
