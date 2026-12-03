# Orientation and azimuthal sampling of the NGC 2403 outer feature

A change of 0.27° in the inferred inclination of the middle ring at fixed projected speed would reproduce the full QUMOND–NFW difference in the 13, 15 and 17 kpc pilot contrast at disc M/L of 0.5. Both endpoints are held fixed in this sensitivity calculation. A common multiplicative speed change across all three rings cancels. The calculation isolates the local acceleration contrast. The absolute speeds also differ between models. [Three-ring contrasts and model assumptions](../rar_pilot_local_contrasts_20261203/README.md) · [Numerical results](geometry.json)

| Disc M/L | QUMOND minus nominal NFW contrast (dex) | Equivalent change at the observed middle-ring speed (km/s) | Equivalent inclination change from 62.9° |
| --- | ---: | ---: | ---: |
| 0.29 | +0.00307 | +0.496 | −0.392° |
| 0.41 | +0.00243 | +0.393 | −0.311° |
| 0.50 | +0.00208 | +0.336 | −0.266° |
| 0.70 | +0.00154 | +0.248 | −0.197° |

For a contrast difference ΔC in dex, multiply the middle speed by 10^(ΔC/2). At fixed major-axis line-of-sight speed the equivalent inclination is arcsin[sin(62.9°) / 10^(ΔC/2)]. These are differential shifts with fixed endpoints. They quantify how accurately the inclination variation must be constrained. Estimating the actual bias requires velocity data. [Photometric NFW reference](../ngc2403_external_halo_1324385/README.md)

## Geometry in the published outer rings

At 3.2 Mpc the three radii correspond to 838.0″, 966.9″ and 1095.8″. We read the dark orientation traces in the original JPEG embedded in de Blok et al. Figure 70. The outer position angle changes by about 2.45° from the inner to the outer measurement. The table gives the midpoint of each selected band of dark rows and its full range including half-pixel edges. Superposed ring-fit symbols and the line thickness limit identification of the adopted curve. The printed figure resolves about 0.685° of inclination and 0.408° of position angle per vertical pixel. These limits describe figure digitization. The original data can carry more information. [De Blok et al., Appendix and Figure 70](https://arxiv.org/html/0810.2100#A1) · [Extraction code](../../tools/ngc2403_outer_ring_geometry.py)

| Radius (kpc) | Inclination estimate (band) | Position angle estimate (band) |
| ---: | ---: | ---: |
| 13 | 64.32° (62.60°–66.03°) | 123.95° (122.92°–124.97°) |
| 15 | 62.60° (60.55°–64.66°) | 124.15° (122.92°–125.37°) |
| 17 | 64.66° (63.29°–66.03°) | 126.39° (125.37°–127.41°) |

As a projection diagnostic, keep the implied major-axis speed V sin(i) fixed at each ring and change the inclination to 62.9°. This changes the published THINGS acceleration contrast from +0.04044 dex to +0.02615 dex at the midpoints. Allowing the three inclinations to vary independently within the digitized bands gives −0.00139 to +0.05305 dex. That range has no sampling probability attached. In this exercise position angle, angular membership and tracer weights are fixed. Their effects on velocities require the spatial data. [Projection values and pixel coordinates](geometry.json)

## Measurements on the observed sky

THINGS releases natural-weighted and robust-weighted moment-1 velocity maps along with the two corresponding moment-0 intensity maps. All four NGC 2403 files are 2048² on the same rotated FK5/J2000 celestial grid. The natural and robust beams from the CLEAN history are approximately 8.75″ × 7.65″ and 6.01″ × 5.17″, respectively. These first moments weight the gas spectrum by intensity. De Blok et al. used Hermite velocities for the published rotation curve and discussed minor-axis sampling in the outer arms. Both reductions use the same observations, allowing a comparison of map weighting, sky coverage and ring geometry. [NGC 2403 data downloads](https://things.www3.mpia.de/Data.html) · [Survey data description](https://arxiv.org/abs/0810.2125) · [Published kinematics and fitting weights](https://arxiv.org/html/0810.2100#S3.SS6)

The prepared analysis measures rotation in annuli 0.5 kpc wide. We adopt the centre (J2000 07h36m51.1s, +65°36′02.9″) and systemic velocity (132.8 km/s) from Table 2. One pass uses the mean inclination and position angle. Another uses the orientation estimated from Figure 70 for each ring and recomputes which pixels fall in that ring. With x = sin(i) cos(θ) and w = |cos(θ)|, the circular-speed estimate is Σ[w x (vlos − vsys)] / Σ[w x²]. We fit both sides together and each separately. The maps also give an equal-pixel comparison, a cut within 30° of the minor axis, and a joint fit of cosine and sine velocity coefficients. The latter records the condition number and omits ill-determined solutions. The sine coefficient can include streaming and geometry errors. [Measurement code](../../tools/ngc2403_outer_velocity.py)

Twelve 30° sectors partition each ring. The estimator measures the change in the three-ring contrast when the same relative sector is removed from each ring and when the brightest sector on each half of the disc is removed. The latter pair is chosen separately in each ring using positive natural-weighted moment-0 emission alone. These sectors trace bright emission. Identifying them with individual arms requires a separate morphological measurement. Each sector has a detected-pixel count, integrated intensity sum, and contribution to the circular fit denominator. The two reductions are compared both on their native valid positive-emission masks and on their intersection. Pixel counts and sector deletion shifts provide coverage and influence diagnostics. Correlations between pixels within a beam limit the statistical interpretation of the counts.

The natural-weighted intensity and [velocity](https://things.www3.mpia.de/Data_files/NGC_2403_NA_MOM1_THINGS.FITS) maps and the robust-weighted [intensity](https://things.www3.mpia.de/Data_files/NGC_2403_RO_MOM0_THINGS.FITS) and [velocity](https://things.www3.mpia.de/Data_files/NGC_2403_RO_MOM1_THINGS.FITS) maps are in the project’s data/things directory. The measurement code verifies the four SHA-256 digests. A manufactured disc with asymmetric masks recovered the injected circular speeds and sine coefficient and reproduced the known acceleration contrast on both maps’ common support. The [Grammar job](../../tools/ngc2403_outer_velocity.sbatch) requests one CPU, 8 GiB and ten minutes for observational postprocessing. The map fits and their implications for arm sensitivity await execution. [Synthetic tests](../../tools/test_ngc2403_outer_velocity.py)
