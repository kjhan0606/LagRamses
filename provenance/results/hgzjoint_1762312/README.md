# Individual finite-layer triples and the simultaneous test

Grammar 1762312 at 6af0086f reads only the [finite-layer forces and case table](../hgz_1762299/README.md). This research made use of data from WSRT HALOGAS-DR1. No velocity maps or spectra enter.

The [analysis](../../tools/hgzjoint.py) retains 11 opposing pairs per ring. Mid of 72, 88 or 104 arcsec selects a triple at 32 arcsec spacing. Mid zero represents the full seven-ring union. Intersect acceleration ratio constraints over M/L from 0.5 through 0.7 for each [case](cases.csv). The [summary](summary.csv) gives common endpoints only when all 64 settings share an interval. They span four isophotes, two deprojections per isophote, two coordinate conventions, two grid spacings and two vertical profiles. They are correlated sensitivity settings. The point frame remains unresolved.

The free column permits a separately optimized common planar vector per setting and ring set, using the [previous linear programme](../hgframe_1762258/README.md). It only needs to be computed from the isolated fields because subtracting a constant vector can be undone in this test. It does not prescribe a physical centre.

Only the isolated 88 arcsec triple and the 32 arcsec stellar reference at 104 arcsec pass in any prescribed setting (8/64 each). Neither has a robust common interval. The free frame admits 26, 23 and 32 settings for the three triples respectively, yet none of the 64 seven-ring unions. No seven-ring conclusion can be rescued solely by changing the common acceleration vector under these mass maps. This excludes no gravity law. Keep NGC 4414 exploratory and retain the velocity holdout. An informative control would use the same footprint deposition for the softened and vertically integrated kernels.

Verify with `sha256sum -c artifacts.sha256`.
