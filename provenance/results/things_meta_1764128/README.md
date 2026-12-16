# THINGS coordinate overlap before any velocity access

Grammar 1764128 at 73c201fe uses [Walter et al. Table 1 and S4G](../things_meta/README.md) and the [cross-match code](../../tools/things_meta.py). The [screen](screen.csv) reports the nearest previously listed galaxy and number of S4G positions within 120 arcsec. Compare SPARC, LITTLE THINGS, LVHIS, HALOGAS, VLA-ANGST and both position lists for MHONGOOSE. A row qualifies only if the nearest prior position is farther than 120 arcsec and exactly one S4G position is within 120 arcsec. The [photometric entries](geometry.csv) include every unique S4G match, even where a prior survey overlaps. This is a coordinate screen. Membership of an earlier catalogue need not imply use of its velocities, and a new match still requires a history check.

Twelve of 34 rows pass. They are NGC 628, NGC 3031, NGC 3077, M81 DwB, NGC 3184, NGC 3351, NGC 3627, NGC 4449, NGC 4736, NGC 4826, NGC 5194 and NGC 5457. The next test uses only the natural and robust integrated intensity maps. A unique coordinate match does not guarantee a complete set of stellar isophotes.

Verify with `sha256sum -c artifacts.sha256`.
