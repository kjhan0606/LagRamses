# DR9 r-band retrieval for three incomplete DR2 optical targets

Grammar 1778639 completed the retrieval inventory in 30 s from revision 8dfd9af5. It queried the [Legacy Survey native FITS cutout interface](https://www.legacysurvey.org/svtips/) for the three positions identified by [the DR10 common-band audit](../rar_p2_partial_cover_1778589/), using DR9, the r band, 0.262-arcsec pixels and a 512-pixel cutout. Requests were sequential and capped at 32 MiB each. The analysis did not open kinematic data.

All three target requests returned HTTP 500. A fourth request at the [survey documentation's example coordinate](https://www.legacysurvey.org/dr9/description/) returned a matched DR9 r-band image and inverse-variance extension with 262144 positive inverse-variance pixels. Its image checksum verifies. An earlier run, 1778631, also returned HTTP 500 at the three target positions without this control.

The control shows that this endpoint could serve at least one DR9 native image during the job. It does not identify the cause of the target HTTP errors or prove absence of imaging there. No target r-band image was obtained; an alternative archive or service must establish coverage. A downloaded image alone would still require primary-pixel masks, PSF, photometric consistency and cross-survey source checks before deriving a stellar mass distribution or selecting a galaxy.

The full job output and its documentation-control FITS file remain at `/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr9_r_1778639`. `artifacts.sha256` verifies the inventory and the image checksum list; `images.sha256` verifies the FITS file there, and `archived.sha256` verifies this compact copy.
