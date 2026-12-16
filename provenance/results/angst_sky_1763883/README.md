# Common sky directions in the stellar imaging screen

Grammar 1763883 at d2fa303e. The [calculation](../../tools/angst_sky.py) first reproduces the [disc-plane sectors](../angst_opposite_1763877/README.md) and their summary byte for byte. It then holds angular wedges fixed on the sky, with position angles east of north modulo 180 degrees. The three deprojected annuli still move with inclination and position angle. The sky direction is shared across the eight geometries. The pixels need not be identical.

For each pair of wedges and each geometry, test the valid fraction at all three radii on both sides. The [coverage table](coverage.csv) reports pairs meeting the chosen fraction in every geometry, then those with both outer medians above the sky-sector scatter in every geometry. The two phase choices move sector boundaries by half a bin. The cuts describe sensitivity and do not change the sample. The [directions](directions.csv) include the range of the circular line-of-sight projection factor at the centres of the wedges. For inclination i and in-plane angle θ from the major axis this is |sin i cos θ|. No kinematic measurement enters the calculation.

| Galaxy | Sectors | Minimum coverage cut | Common pairs at phases 0 and ½ | Also above sky scatter at phases 0 and ½ |
|---|---:|---:|---:|---:|
| DDO 99 | 12 | 50% | 4, 4 | 2, 3 |
| DDO 99 | 12 | 75% | 2, 2 | 0, 1 |
| DDO 99 | 24 | 50% | 7, 8 | 5, 4 |
| DDO 99 | 24 | 75% | 2, 2 | 1, 0 |
| DDO 190 | 12 | 50% | 6, 6 | 4, 2 |
| DDO 190 | 12 | 75% | 5, 3 | 3, 0 |
| DDO 190 | 24 | 50% | 11, 10 | 5, 4 |
| DDO 190 | 24 | 75% | 6, 7 | 3, 2 |

For illustration, at 24 sectors and zero phase, the 52.5° pair in DDO 99 has minimum coverage 0.877 and projection factors 0.724–0.881. The 82.5° pair in DDO 190 has minimum coverage 0.822 and projection factors 0.456–0.545. These examples were chosen after inspecting the imaging. They are not frozen velocity tests. The narrow wedges can share a beam, especially near the inner radius. They must not be counted as independent velocity samples.

Both galaxies retain some common stellar coverage at the 50 percent cut. The higher cut shows strong dependence on the angular boundaries. Keep the original aperture set. H I support still requires calibrated integrated intensity maps with masks and beam metadata. No velocities were opened.

Verify with `sha256sum -c artifacts.sha256`.
