# NGC 1744 photometric parent candidates

Grammar 1758264 at 72e21459 uses the verified z=0 25 Mpc/h 256³ collisionless parent. The [selection script](../../tools/ngc1744_parent.py) reads the four [stellar budgets](../ngc1744_centres_1751479/products/budgets.csv). It reproduces the nominal NFW parameters, then varies the forward stellar offset by ±0.15 dex and concentration by ±0.11 dex with zero included. Convert each physical NFW profile to the parent's 200c convention. Cases A through C share the same stellar mass. They are not independent anchors.

Use the intersection of the four mass envelopes in the 830 eligible groups. Rank by log mass distance from the geometric midpoint of the extreme nominal targets. Trace the nearest 12 groups as in the [NGC 2403 pilot](../lcdm_photometric_zoom_1578501/README.md). No halo shape, modeled acceleration pattern, measured speed or gas-flow fit enters. Compare five centres, requiring bracketed crossings, centre shifts up to 0.1 R200c, spherical mass changes up to 5 percent and a listed qualifying neighbour beyond three radii. Export the first two passing regions from the union of HOP members and particles within three radii of the initial HOP centre.

The counts use all parent particles in spherical shells with edges 112 through 208 arcsec in steps of 16 arcsec at 9.3 Mpc. They measure three-dimensional sampling across the six projected ring radii, without assuming a disc normal. Counting includes any nonmembers and provides no collisionless shape estimate. The coarse ID mapping was inferred from the initial conditions. The region lists need buffer and contamination tests before production.

## Results

The common mass interval contains 116 candidates. The nominal midpoint is 1.43454 × 10¹¹ solar masses. If the halo mass remains unchanged and the high-resolution region is complete, level 12 would give about 4.86 million CDM particles inside R200c. This is a mass budget. The observed region needs its own force and sampling tests.

| Group | M200c in 10¹¹ solar masses | Maximum centre shift (kpc) | Count across the six shells | Three-radius trace cells |
|---|---:|---:|---:|---:|
| 450 | 1.4341 | 8.42 | 18–27 | 2098 |
| 470 | 1.4386 | 5.83 | 19–25 | 2334 |
| 480 | 1.4396 | 5.21 | 25–35 | 2306 |
| 459 | 1.4479 | 10.19 | 16–26 | 2226 |
| 492 | 1.4167 | 7.19 | 10–18 | 1774 |

Only these five of the nearest twelve pass. Even a passing centre shift can approach the scale of the 5.41–9.02 kpc ring centres. These counts are too sparse for a resolved radial quadrupole or a test of disc alignment. The three-radius bounding box occupies 6.69 percent of the parent volume for 450 versus 0.056 percent for 470. This difference motivates inspecting 470 first for a buffered zoom geometry. The box fractions alone cannot predict the aligned MUSIC cost. No zoom ICs or new snapshots were generated.

[Mass scenarios](products/mass.csv) · [Shortlist](products/shortlist.csv) · [Local counts](products/counts.csv) · [Five centres](products/center_sensitivity.json) · [Trace](products/candidate_traces.npz) · [450](products/points_g450.txt) · [470](products/points_g470.txt)
