# Exploratory opposing-ray gravity test

Grammar 1762246 at 8074a929 uses the [H I calibration](../hgunit_1762228/README.md), [S4G masks](../hgmask_1762207/README.md) and [TAN alternative](../hgtan_1762213/README.md). This research made use of data from WSRT HALOGAS-DR1. No observed rotation values enter.

Use the largest integrated positive connected component of the H I moment-zero map, multiply by 1.36 for helium and omit molecular gas. Adopt solar AB magnitude 6.02 at 3.6 microns ([Sahu et al. 2019, Table 1](https://doi.org/10.3847/1538-4357/ab0f32)). Multiply MJy per steradian by 10^6 × 10^(0.4 × 6.02) / (3631 × 100) to obtain projected solar luminosity per square parsec. Use the nominal pixel solid angle, aperture radius 176 arcsec in the disc and a flat background. Fill missing light with a 4 arcsec annular median, then clip negative light to zero. Sky, missing light, noise bias, unresolved structure, nonstellar emission and the different beams remain systematic uncertainties.

Deproject projected pixel masses using each [fixed geometry](../hgphot_1762155/README.md). Distance cancels between mass and squared separation. Deposit at 1 arcsec spacing. Sum isolated Newtonian forces with Plummer lengths of 8 and 16 arcsec and subtract the central acceleration vector before taking inward radial components. Neither length establishes convergence. The fields in forces.npz are in units of 10^-10 m/s² with axes (gas or unit M/L light, radius, side, ray). Index r stores radii in arcsec. Rays span −5 to 5 times π/32 from each major axis direction.

For 11 opposing pairs at each of three radii, require both inward accelerations positive and their ratio within 10^±0.05. Intersect the linear constraints over a single M/L from 0.5 through 0.7 per triple. The [cases](cases.csv) list feasible intervals and worst log differences at 0.5, 0.6 and 0.7. Sym=1 averages opposing stellar accelerations before adding gas, while sym=0 retains the observed light asymmetry subject to filling. The [summary](summary.csv) counts correlated settings, not independent trials. This is a selection test for matched baryonic acceleration, with no inference about gravity laws.

## Outcome

No asymmetric stellar map passes in either galaxy (NGC 4414 0/96, NGC 2541 0/64). Symmetrizing the light alone admits 96/96 and 0/64 respectively. The apparent success for NGC 4414 depends on removing measured asymmetry. Check freedom in the chosen central acceleration before attributing the mismatch to radial structure. Neither target qualifies for a blind velocity comparison from these settings.

Verify with `sha256sum -c artifacts.sha256`.
