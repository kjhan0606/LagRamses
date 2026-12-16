# Which halo bounds limit a DDO 154 match?

Grammar 1763231 at a89a076b. Reuse the [six synthetic disc fields](../ddjointmass_1763220/README.md). Each fit compares a spherical coreNFW halo plus the same Newtonian disc with its QUMOND counterpart. No observed speeds enter.

The [scan](../../tools/ddwide.py) doubles each of three ranges, individually and in combination.

* M doubles the forward stellar mass offset at fixed halo mass from ±0.15 to ±0.30 dex. Invert the same relation to obtain halo mass bounds.
* C doubles the concentration offset at fixed halo mass from ±0.11 to ±0.22 dex.
* R doubles the maximum core radius from 4.55 to 9.1 kpc. The lower bound stays at 1.1375 kpc.

These changes test sensitivity without assigning probabilities. Keep the exponent n in [0,1]. Near zero the cusp mass scales as r² and the core multiplier as rⁿ, giving density proportional to r^(n−1). Larger exponents produce central depletion. Search from eight starts plus all optima of nested smaller domains. Verify the objective never worsens on expansion and recover the six original speed vectors to 10⁻⁵ km/s. Check the work integral at two quadrature orders. The stellar return assumption is 40 percent.

The [table](scan.csv) gives the optimized RMS logarithmic squared-speed difference at 120–300 arcsec. Speed RMS in km/s is reported separately there, at 60–90 arcsec, at 330–390 arcsec and over the five omitted radii together. The [signed differences](residuals.csv) subtract QUMOND from the halo plus disc. All radii belong to a single pilot.

## Interpretation

M alone lowers the log objective more than C alone for each of the six fields. The difference between these effects is small for the Zhang normalization. R alone leaves every original optimum unchanged to numerical precision. With both M and C widened, increasing the radius ceiling improves all six fits.

| Height (kpc) | Mass scale | Base fit RMS | MCR fit RMS | MCR inner RMS | MCR outer RMS | MCR work / SN |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0.20 | SPARC | 1.280 | 0.680 | 3.171 | 2.398 | 11.00% |
| 0.20 | KINGFISH | 2.544 | 1.594 | 0.741 | 4.979 | 14.12% |
| 0.20 | Zhang | 2.986 | 1.932 | 1.042 | 5.828 | 15.11% |
| 0.65 | SPARC | 0.794 | 0.485 | 3.686 | 1.451 | 11.90% |
| 0.65 | KINGFISH | 1.959 | 1.048 | 1.647 | 3.482 | 14.30% |
| 0.65 | Zhang | 2.397 | 1.378 | 0.949 | 4.321 | 15.29% |

The most flexible fits still reach both new upper bounds on halo mass and concentration. For the SPARC normalization the two inner radii show larger RMS than the three outer radii. Both lower mass normalizations reverse that ordering at both heights. The fit-band ordering persists. The best log matches require more endpoint work than the base solutions. These values describe the selected optima. They do not give a minimum energy for reaching an observational tolerance. That question requires a constrained fit. Realistic halo prevalence and noise remain open.

Verify with `sha256sum -c artifacts.sha256`. Full parent files remain in the Grammar analysis directory.
