# What the NGC 2566 acceleration matches require

The four fixed PHANGS annuli give two possible baryonic acceleration matches in the [80-galaxy screen](phangs_annular_mass_screen_2026-12-21.md). We kept the same radii, input surface densities, distance, inclination, truncations and gravity kernels. The question is whether data independent of the rotation curve can constrain the mass normalization and resolve those rings.

## How far can the masses move?

[Grammar 1800941](results/ngc2566_mass_1800941/limits.csv) intersects the constraints for both pairs in all four radial force calculations. Inward acceleration stays positive at every vertex of the original mass box. The two-sided 0.03 dex tolerance therefore gives linear inequalities in the three mass coefficients. We enumerated the vertices of their bounded intersection and verified each extremum independently by linear programming. To check an extremum of a ratio we optimized the corresponding numerator minus the trial ratio times the denominator. The [signed forces](results/ngc2566_mass_1800941/fields.csv) are in (km/s)²/kpc per nominal mass coefficient. The full calculation uses the previous 0.25 and 0.5 kpc softenings and 17 and 18 kpc disc edges.

| Scale relative to the PHANGS profiles | Minimum | Maximum |
|---|---:|---:|
| Stellar | 0.6000 | 0.6458 |
| Atomic gas | 1.1149 | 1.2000 |
| Molecular gas | 1.1416 | 1.2647 |
| Stellar scale / atomic scale | 0.5000 | 0.5382 |
| Molecular scale / atomic scale | 0.9514 | 1.0540 |

Each row gives a marginal range. The allowed combinations are correlated. Because multiplying every component by the same positive number cancels from the within-pair ratios, the stellar-to-atomic scale ratio is the more direct test. The individual intervals also depend on the three adopted mass bounds. The mass coefficients scale entire published profiles. A radial gradient in stellar mass-to-light ratio or the CO conversion factor needs its own model. The test does not measure a stellar mass from the galaxy's rotation.

## Native-resolution W1 map

We obtained the AllWISE 3.4 μm coadd and inverse variance from the [unWISE archive](https://unwise.me/imgsearch/) for a 320-pixel square at RA 124.690033°, Dec −25.499519°. The [source archive](https://unwise.me/cutout_fits?version=allwise&ra=124.690033&dec=-25.499519&size=320&bands=1&file_img_m=on&file_invvar_m=on) contains tile 1250m258. We queried the [IRSA TAP service](https://irsa.ipac.caltech.edu/TAP) for ra, dec, k_m, ph_qual and cc_flg from fp_psc within 0.18° at K < 14.5. Both input digests are pinned in the job. The cutout and the extraction from the published PHANGS table use WISE light from the same sky. The native cutout tests resolution without supplying an independent absolute mass calibration.

We selected 36 isolated catalogue sources beyond 170 arcsec with clean, high-quality K photometry in the range 9–12.5 mag. We fit each source twice, using an elliptical Gaussian core and an elliptical Moffat profile. We deprojected each fitted beam using its orientation and the catalogue disc geometry. The median major-axis FWHM is 6.17 and 6.08 arcsec, respectively. The closest rings are separated by 2.39–2.51 deprojected major-axis beam widths across both fits to all 36 sources. These estimates describe the sampled point-source cores and omit extended PSF wings. [Source-by-source fits](results/ngc2566_mass_1800941/psf.csv).

All four rings are inside the native W1 field with positive inverse variance. Masking 15 arcsec around 2MASS sources with K ≤ 13.5 leaves 74.4–91.0% of each ring in this geometry. That test measures usable area. A stellar surface-density measurement still requires a background model, fluxes and subtraction of foreground objects. [Angular coverage](results/ngc2566_mass_1800941/coverage.csv).

## Atomic and molecular gas

The PHANGS source table identifies VLA data for NGC 2566. The paper gives a 15–35 arcsec central percentile range across its heterogeneous H I sample. We could not verify a galaxy-specific H I beam and footprint from the public PHANGS release listing or the annular product. The 7.29 arcsec circular-beam allowance is specific to this quartet. The survey range does not establish the NGC 2566 beam. [Sun et al., §2.3 and Table A1](https://doi.org/10.3847/1538-3881/ac74bd), [PHANGS data releases](https://www.phangs.org/data).

For CO(2–1), [Grammar 1800951](results/ngc2566_co_1800951/co_rings.csv) used the full-resolution ALMA integrated intensity and uncertainty images with the broad and strict masks. The headers give a 1.278 arcsec circular beam. We sampled 720 equal azimuths per ring and repeated the calculation with a 0.25° shift. At 15.25 kpc only 45.1–45.3% of the circumference falls inside the image rectangle. Only 30.4–30.6% has both a finite intensity and a finite positive uncertainty. Neither mask gives a single sample above three times its quoted intensity uncertainty there. The corresponding fractions above this threshold in the broad mask at 7.75, 10.25 and 12.75 kpc are 5.1–5.6%, 7.9–8.2% and 5.6–5.7%. Each percentage uses the entire ring as its denominator. Neighbouring samples share a beam. Both maps use the same underlying data. Non-detection and missing area cannot be set to zero molecular mass. [PHANGS-ALMA products for NGC 2566](https://www.canfar.net/storage/vault/list/phangs/RELEASES/PHANGS-ALMA/by_galaxy/ngc2566).

Native W1 imaging resolves the four radii. The outer CO map provides neither a complete molecular mass constraint nor a resolved velocity tracer around the outer ring. Without independent constraints on the coupled mass scales and a demonstrated H I or other kinematic footprint, we keep this quartet out of the independent test. We used no observed rotation speed to reach this decision.
