# Direct stellar coverage on HALOGAS rays

Grammar 1762207 at fe49d633. Download the P1 NAME.phot.1.fits and P2 NAME.1.final_mask.fits products for [NGC4414](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC4414/) and [NGC2541](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC2541/) into data/halogas/s4g. The [IRSA description](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/pipelines_readme.html) defines nonzero masks and uncorrected sky. See [geometry and selection limitations](../hgphot_1762155/README.md). No velocities used.

Each [case](cases.csv) tests 66 sectors, 11 per side on three rings 32 arcsec apart. Each [sector](sectors.csv) covers 8 arcsec radially and π/32 in disc azimuth. We keep only finite, unmasked pixels. Empty sectors count separately from nonpositive median signals. The half-coverage diagnostic is descriptive. The repeated sectors and geometries are correlated.

Job 1762190 stopped because some background sectors had insufficient data. For each galaxy, four of six opposing pairs had over 100 valid pixels on both sides at 190–235 arcsec. Adopt the median of their eight medians for this diagnostic only. [Summary](summary.csv) gives the sector range in MJy/sr and positive-light centroid offsets in arcsec relative to S4G inside circular apertures. Offsets stay below 0.30 arcsec for NGC 4414 and 0.49 for NGC 2541. These are internal centring checks.

NGC 2541 retains at least 50.74 percent coverage everywhere. In NGC 4414, five of eight geometries at middle radius 88 arcsec have an empty sector. All geometries at 72 and 104 arcsec include at least one sector below half. The image and mask WCS agree, but Astropy applies SIP coefficients despite a TAN header. Check the [pure TAN variant](../hgtan_1762213/README.md) before inference.

Verify with `sha256sum -c artifacts.sha256`.
