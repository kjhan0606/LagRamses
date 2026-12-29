# How much of an imposed change in rotation can the simulated spectra recover?

Grammar job 1894582 used the shared [initial DDO 154 gas](../iv_live_1894544/)
and an artificial 10 per cent increase in azimuthal speed outside the
middle ring. The change in the outer minus inner RAR residual is
0.082785 dex. The [recovery procedure](../../iv_spectrum_design.md)
uses the known inclination and no noise. The fit has no gravity input.
When calculating D we use the actual baryon field in both cases.

| Inclination | No added beam | 0.5 kpc FWHM | 1 kpc FWHM |
| --- | ---: | ---: | ---: |
| 40° | 0.08261 | 0.08157 | 0.07538 |
| 60° | 0.08078 | 0.07836 | 0.07040 |
| 75° | 0.07360 | 0.06888 | 0.05807 |

The entries are differences in dex. Each view recovers the sign.
The largest underestimate is 0.02472 dex, about 30 per cent of the
injected change. In that view finite thickness and the beam mix gas
from the two radial windows. The experiment cannot establish a
universal correction for other velocity fields. These are nine
views of one mock disc. The injection is independent of the
external-field prediction.

[Recovery table](recovery.csv) · [Individual fits](spectra_rings.csv).
Velocities are in km/s. Verify the compact archive with
`sha256sum --strict -c artifacts.sha256`.
