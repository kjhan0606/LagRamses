# SkyMapper image acquisition for two candidate positions

Grammar job 1778922 completed with exit code 0. Following the [metadata
query](../rar_p2_skymapper_metadata_1778897/), it retrieved one 100 s
main-survey exposure and its pixel mask in each of g, r, i and z for each
of two fixed WALLABY positions. The choice was the smallest positive
metadata FWHM among available main-survey exposures of at least 90 s.
It did not access a velocity map, rotation curve or spectral cube.

All eight image/mask pairs were downloaded and each image is 271 by 271
pixels. Image and mask celestial WCS coordinates agreed at the three
sampled positions; the masked fractions in the cutouts ranged from zero
to about 1.10%. The eight image files and eight masks, together about 2 MB,
remain in `/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_skymapper_images_1778922/images/`.
The original job verified their hashes against `artifacts.sha256`; the
compact Git archive contains metadata and hashes, not the FITS pixels.

The two positions use the same exposure in each band, so their imaging
systematics are correlated. Both also have an existing source-separation
hold near DDO 161 and another WALLABY detection; see the [overlap
screen](../rar_p2_dr2h_overlap_1773240/). Image availability and the
three-point WCS check do not establish source separation, photometric
calibration, depth, sky uncertainty, galaxy association, or eligibility
as independent test galaxies. DR4 single exposures need a sky estimate,
spatial zeropoint-gradient treatment, and appropriate passbands before
inferring stellar mass. No model comparison is implied here.

`images.json` records image identifiers, checksums, exposure and mask
statistics. `artifacts.sha256` describes the full original job output,
including FITS files that are not in this compact archive. The separate
`archived.sha256` covers the files actually copied here.
