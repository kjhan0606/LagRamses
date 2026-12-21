# NGC 247 resolves four rings and has prior kinematic use

NGC 247 can test how beam convolution and incomplete H I emission affect an internal comparison. Its rotation curve already contributed to the project's analysis of RAR residuals. We exclude it from a test that requires a galaxy with previously unused kinematics.

## Angular resolution and H I coverage

[Grammar 1800817](results/ngc247_hi0_1800817/rings.csv) samples the four radii chosen in the [SPARC baryonic analysis](sparc_four_radii_2026-12-21.md). The pairs are 7.53–9.69 and 8.62–10.76 kpc at 3.7 Mpc. Both pairs meet the 0.03 dex baryonic matching tolerance with the nominal mass model. They tolerate 78.46% of each adopted mass half-range when expanded together about the nominal values.

We read the two VLA-ANGST integrated intensity maps, identified by [checksums](results/ngc247_hi0_1800817/inputs.sha256). We used the [IRSA S4G centroid and two 3.6 μm isophotal position angles](results/ngc247_hi0_1800817/s4g.csv), −8.1° and −7.9°, and SPARC inclinations of 71°, 74° and 77°. With these orientations we transformed the beam ellipse to the disc plane and divided the smallest adjacent radial gap by its major-axis FWHM. We independently evaluated the beam from the released map header and the beam quoted for the spectral cube. [VLA-ANGST, Table 3](https://arxiv.org/pdf/1208.3737#page=41).

| Map weighting | Smallest gap in map beam widths | Same gap with published cube beam |
|---|---:|---:|
| Natural | 2.13–3.08 | 2.05–2.96 |
| Robust | 2.66–3.84 | 2.65–3.84 |

All four rings fall inside the images. At 720 equally spaced disc azimuths per ring we sampled the nearest image pixel. Across the two position angles and three inclinations the robust map has positive finite intensity along 100% of both inner rings, 90.1–100% at 9.69 kpc and 56.5–100% at 10.76 kpc. The natural map gives 100%, 100%, 90.7–100% and 56.9–100%. Positive intensity measures angular coverage under the archive mask. It supplies neither a velocity error nor independent detections at each sampled point. The weakest outer-ring coverage and the sensitivity to inclination limit the interpretation of an azimuthal average. No spectral cube or velocity map entered this calculation.

Job 1800807 stopped at its beam consistency check. The natural map header records 8.983 × 5.937 arcsec at 9.51°, while the survey lists 9.0 × 6.2 arcsec at 10.5°. The two resolution estimates above show the effect of that difference. The robust image and tabulation agree at the published precision. The [analysis](tools/ngc247_ring_coverage.py) pins each header to the downloaded product. To reproduce, use the two Mom0 files under https://www.vla.nrao.edu/vla-angst/ with the filenames in the checksum manifest. The photometric row comes from IRSA TAP table `s4gcat`, object `NGC0247`. The [batch script](tools/ngc247_ring_coverage.sbatch) names the input revisions and runs without snapshots.

## Previous use of observed velocities

The [membership table](results/ngc247_hi0_1800817/sample_history.csv) joins exact SPARC galaxy names. The earlier flags came from the 99 names in `reports/sparc_rar_galaxy_influence_1266796/leave_one_out.csv`, column `omitted_galaxy`. The larger set contains the 149 distinct entries in `reports/sparc_rar_surface_density_1260972/galaxy_summaries.csv`, column `galaxy`. Its archived analysis computed observed radial acceleration from squared rotation speed and a residual relative to the empirical RAR. We inspected only membership in the two output tables. Their SHA-256 digests are respectively `9095be1e6d594f974e9c8b67aca7c1e67c48c44e015ac3b70b15843e915b6cd1` and `3a9ce9d7933e2077251ebd6f8f90e0552a44e14c3442bdcf3ef0af555cfa1c17`.

All 99 names occur in the 149. Of 76 galaxies outside the 99, another 50 already contributed velocities to the surface-density study, including NGC 247. The other 26 require checks against other analyses before any claim of independence. Among 14 galaxies with a possible four-radius match at the lower distance bound, only F563-1 is absent from both lists. It fails the adopted 6 arcsec planning cut. All three candidates that pass that cut have prior use. For reproduction, filter [quartets.csv](results/rar_fire_quartets_1797689/quartets.csv) on `distance=possible=1`, optionally require `beam_limit_arcsec >= 6`, and count each name once. This updates the interpretation of the earlier 99-galaxy flag. A future prospective test with the same criteria needs another sample. The archived results do not establish which gravity model fits NGC 247.
