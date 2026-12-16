# Opposite sectors in five VLA-ANGST candidate stellar images

The [image audit](../../tools/angst_opposite.py) uses only the ten registered S4G light and mask images. It verifies their digests, the catalogue and the [previous pipeline](../vla_angst_light_1763831/README.md), then independently reproduces the unmasked fractions and signed median light of all 120 SIP annuli. No H I intensities, channel data, velocity maps or rotation curves enter this audit.

The [pairs](opposite.csv) are diametrically opposite angular sectors at deprojected radii 40, 72 and 104 arcsec, each with a radial half-width of 4 arcsec. For each pair the minimum coverage uses all six component sectors. The [summary](summary.csv) gives ranges over the same eight geometries and two angular origins separated by half a bin. Dividing the disc into 12 or 24 sectors gives six or twelve possible pairs. The 50 and 75 percent valid-pixel cuts are diagnostic sensitivities. These overlapping samples do not furnish independent tests.

The outer-light check compares each of the two outer medians with the scaled scatter of sky-sector medians in the previous analysis. It does not estimate a detection significance. The linear contrast uses the mean of the two opposing sector medians at 72 arcsec minus the average at 40 and 104 arcsec. A constant additive sky cancels. Pair light is in MJy/sr. A missing sector leaves the contrast undefined and a zero coverage prevents retention at either cut.

Grammar 1763877 at 0f4b5854 completed the 1,440 pair checks. The following ranges use twelve sectors with at least half the pixels available in every component.

| Galaxy | Available pairs of six | Also above outer sky scatter on both sides |
|---|---:|---:|
| DDO 6 | 0–2 | 0–2 |
| DDO 99 | 4–5 | 2–5 |
| DDO 181 | 6 | 0–1 |
| DDO 183 | 6 | 4–6 |
| DDO 190 | 6 | 3–5 |

DDO 99 and DDO 190 retain some opposing stellar support in each tested geometry. DDO 181 illustrates the difference between unmasked area and usable light. DDO 183 remains subject to the earlier beam limitation. The counts can refer to different sky directions in different orientations. No inference about available H I pairs or a gravitational preference follows. The velocity selection is unchanged.

Verify retained files with `sha256sum -c artifacts.sha256`.
