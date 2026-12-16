# VLA-ANGST integrated H I products for DDO 99 and DDO 190

The [NRAO index](https://science.nrao.edu/science/surveys/vla-angst/data-products) returned HTTP 404 to the working host. The [20 August 2024 archived index](https://web.archive.org/web/20240820055142/https://science.nrao.edu/science/surveys/vla-angst/data-products) supplied the original file names. Downloaded eight gzip FITS products directly over HTTPS from www.vla.nrao.edu on 16 December 2026. Cite [Ott et al. 2012](https://doi.org/10.1088/0004-6256/144/4/123). The [manifest](maps.csv) records URLs and digests for /home/kjhan/BackUP/rar/data/vla_angst/hi_moment0_20261216. No spectra, channel cubes, velocity fields or linewidth maps were retrieved. This supersedes the access limitation in the [initial screen](../vla_angst_metadata/README.md) for these two objects only.

Grammar 1763900 at e13aad65 checked the two celestial axes on each 1024 by 1024 image and the singleton axes. The [audit](../../tools/angst_hi0.py) reads the last CLEAN beam from AIPS history and checks both axes and angle against the published beam to 0.055 in arcsec or degrees. Astropy warns that the BLANK keyword does not apply to floating-point arrays. We count finite and positive pixels separately.

The index describes Jy per beam times km/s. The moment-zero headers specify JY/B*M/S. Divide by 1000 for Jy per beam times km/s. In the optically thin low-redshift convention the estimated H I column per native unit is 1.104 × 10²¹ divided by the product of beam FWHM axes in arcsec. The [ratios](calibration.csv) of released to estimated column at common positive pixels have medians 1.000385 to 1.000425. These two reductions of the same underlying data check units, without providing an independent flux calibration.

| Galaxy | Imaging | Nominal signed sum (Jy km/s) | Shared positive pixels | Different finite masks |
|---|---|---:|---:|---:|
| DDO 99 | Natural | 29.265 | 75,587 | 0 |
| DDO 99 | Robust | 30.701 | 63,006 | 4,259 |
| DDO 190 | Natural | 22.358 | 34,233 | 0 |
| DDO 190 | Robust | 22.035 | 28,425 | 5,125 |

The robust maps have different blanking patterns. DDO 99 has extra column pixels. DDO 190 has extra intensity pixels, including nonpositive values. Preserve both masks. Evaluate support on the common positive pixels and compare with the finite moment footprint. Missing pixels are not physical zeros. Total flux recovery, masking bias and primary-beam corrections require separate checks before mass modelling.

Verify with `sha256sum -c artifacts.sha256`.
