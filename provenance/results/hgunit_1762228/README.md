# Local H I conversion

This research made use of data from WSRT HALOGAS-DR1. Grammar 1762228 at 23891cf5 uses [Heald et al.](https://doi.org/10.5281/zenodo.3715549) HR_mom0m and HR_coldens maps. Download NAME-HR_mom0m.fits into data/halogas/moment0 alongside the [column inputs](../halogas_inputs/README.md). Published MD5 checksums, spatial grids and beam metadata agree with the expected pairs. No velocity fields or spectra used.

The [script](../../tools/hgunit.py) uses the low-redshift, optically thin approximation and Gaussian beam area (see [Meyer et al. 2017](https://doi.org/10.1017/pasa.2017.31)). K gives kelvin per Jy per beam. Column gives atoms per square centimetre per Jy km/s per beam, and sigma gives projected solar masses per square parsec per same unit. Use the moment-zero product for subsequent calculations. Multiply sigma by inclination cosine only for a face-on surface density. Pixel mass integrated over projected area already contains the geometric factor.

Both products carry the same intensity header. The column data numerically represent atoms per square centimetre. Their median excess relative to the local conversion is 0.04225 percent for NGC 2541 and 0.04223 percent for NGC 4414 with identical positive masks. The [summary](summary.csv) reports all positive pixels, including any companions. The integrated mass coefficient agrees with 235600 times flux to within 0.5 percent. These are internal normalization checks on related data products. They do not measure absolute flux accuracy, self-absorption, molecular gas or missing emission. No helium included here.

Verify with `sha256sum -c artifacts.sha256`.
