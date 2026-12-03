# Local acceleration contrasts in three RAR pilot galaxies

The outer H I feature reported in NGC 2403 changes amplitude across published velocity curves. At 13, 15 and 17 kpc on the THINGS distance scale, the THINGS contrast is +0.0404 dex and the SPARC contrast is +0.0023 dex. The fixed-source QUMOND and photometry-based NFW predictions differ by 0.0021 dex at disc M/L of 0.5. For NGC 7793, the outer speed decline seen in several tracers also gives little separation between the predicted local curvatures. In DDO 154 the measured curvature differs between H I reductions by an amount comparable to the entire spherical-halo prediction. These are retrospective tests of how to measure features in three development galaxies. [Three-panel comparison (PDF)](comparison.pdf) · [Numerical results](summary.json)

## NGC 2403

De Blok et al. identified a feature near 15 kpc and traced much of its H I emission to two outer arms. They discuss the sensitivity to tilted-ring weighting and the low leverage of sightlines near the projected minor axis. We took the feature centre from their paper and chose symmetric radial offsets of 2 kpc as a pilot measurement. The statistic is the centre value of log₁₀(V²/R) minus the interpolation of the endpoint values in log₁₀ R. Positive contrast means the acceleration at the centre exceeds the local power law joining the endpoints. Speeds are interpolated on each native grid before taking logarithms. [De Blok et al., §4.3 and Figure 7](https://arxiv.org/html/0810.2100#S4.SS3) · [Contrast definition](../ngc2403_external_halo_1324385/README.md#local-acceleration-contrasts)

| Velocity curve | Contrast (dex) | Linearized σ, diagonal (dex) | Largest σ allowed by marginal errors (dex) |
| --- | ---: | ---: | ---: |
| THINGS | +0.0404 | 0.0221 | 0.0463 |
| Begeman | +0.0011 | 0.0152 | 0.0261 |
| Sicking | +0.0084 | 0.0642 | 0.0976 |
| Fraternali et al. | −0.0073 | 0.0164 | 0.0312 |
| SPARC | +0.0023 | 0.0141 | 0.0273 |

We recovered the four H I curves and the two halves of their plotted velocity error bars from Figure 7. All four curves use the same distance in that figure. The THINGS path has 288 rings at 4″ intervals. Using them to calibrate the plotted horizontal axis gives an effective scale corresponding to 3.224 Mpc, while the printed Table 2 value is 3.2 Mpc. We used angular separation to register the four curves, assigned the listed 13, 15 and 17 kpc at 3.2 Mpc and sampled SPARC and the model at 12.8375, 14.8125 and 16.7875 kpc at 3.16 Mpc. We symmetrized the two plotted bar lengths. Their outer differences are at most one vector-coordinate unit, about 0.081 km/s on the vertical axis. The independent velocity envelopes in the paper's mass-model Figure 25 agree with the THINGS speeds and errors to within 0.28 and 0.11 km/s after excluding the first bar, which Figure 7 clips at zero. [Figure source](https://arxiv.org/src/0810.2100) · [SPARC comparison and sources](../ngc2403_external_halo_1324385/README.md)

The FR02-based disc model gives contrasts of +0.00451 dex in QUMOND and +0.00244 dex with the nominal photometric spherical NFW halo at M/L of 0.5. The nine halo scenarios span +0.00225 to +0.00257 dex. For M/L between 0.29 and 0.7 the QUMOND values range from +0.00353 to +0.00608 dex. The gas force uses 44 samples of the published azimuthally averaged Fraternali H I profile, including a 1.33 mass factor for helium. The azimuthally averaged mass model cannot predict the two arms' separate velocities. The model separation is smaller than the variation among published velocity curves at fixed angular radii. These curves share an object and some inputs, so their spread supplies a reduction sensitivity and has no assigned sampling distribution. [Mass maps and field solutions](../ngc2403_fr02_boxes_20261118/README.md) · [Independent halo calibration](../ngc2403_external_halo_1324385/README.md)

We repeated the calculation at half-widths of 1, 1.5 and 2.5 kpc and with a 0.5 kpc full-width radial average around each of the three main radii. The latter is an exact integral of the linearly interpolated speed in each aperture and uses identical angular apertures for the models. This spans about 32″, or four nominal 8″ THINGS beams along the major axis. The smoothed THINGS contrast is +0.0342 dex. Its diagonal uncertainty falls to 0.0106 dex, while the maximum allowed by the native marginal errors is 0.0494 dex. The smoothed QUMOND and nominal NFW contrasts are +0.00447 and +0.00242 dex. Radial averaging alone cannot establish the gain in precision without the off-diagonal errors. A sky-plane beam and a tilted-ring velocity extraction act differently from this one-dimensional average. [THINGS beam and cube tests, §3.4](https://arxiv.org/html/0810.2100#S3.SS4) · [Windows and aperture results](summary.json)

At M/L of 0.5, shifting only the NGC 2403 middle-ring inclination by −0.27° at fixed projected speed gives the same contrast change as the two nominal models. The Figure 70 orientation estimates also allow a fixed-ring projection sensitivity test. [NGC 2403 inclinations, position angles and velocity maps](../ngc2403_outer_velocity_20261203/README.md)

## NGC 7793 and DDO 154

For NGC 7793 we sampled the 240″, 300″ and 390″ rings of the existing outer comparison. The measured contrasts are +0.0027 dex in THINGS, −0.0242 dex in Hα and approximately 0.0000 dex in the Carignan–Puche H I curve. The fixed QUMOND solution gives +0.00468 dex, and the two photometric halo calibrations with their scatter span +0.00167 to +0.00337 dex. While the overall 240″–390″ speed drop is 14–16 km/s across the three tracers, the THINGS uncertainty for *curvature* is 0.0429 dex even under diagonal errors. A falling speed and a localized deviation from a power law answer different physical questions. The radial warp remains important in interpreting the former. [Outer decline and inclination](../ngc7793_things_outer_20261203/README.md) · [Halo calibrations and compiled fields](../ngc7793_photometric_halo_20261203/README.md)

For DDO 154 we use the previously selected 1.97, 3.95 and 5.92 kpc SPARC radii. The SPARC and Iorio contrasts are +0.1054 and +0.1039 dex. The THINGS value of +0.0455 dex falls inside the +0.0363 to +0.0468 dex range of the spherical NFW reference with tabulated baryon forces. The angular identification, inclination and pressure treatment affect these comparisons. A matched DDO 154 three-dimensional QUMOND solution on the new baryon sources is still needed for this comparison. [Velocity comparisons](../ddo154_things_feature_20261203/README.md) · [Inclination sensitivity](../ddo154_things_inclination_20261203/README.md) · [Fixed-source inputs](../ddo154_fixed_source_inputs_20261202/README.md)

In the figure the dots mark measured contrasts. Their whiskers span extrema from varying each native speed within its reported error, with no joint confidence level assigned. The diamonds show fixed QUMOND predictions. The blue intervals span the grid of photometric halo models. In the tables the maximum linearized σ sums the absolute native error contributions, allowing arbitrary correlations consistent with the marginal errors. We keep correlations induced by radial interpolation and integration, including a native speed used in two different target apertures. The 32 corners of the one overlapping Begeman point-sample case reproduce the reported extrema. The correlation matrices of the published errors remain unmeasured. [Error propagation](../ddo154_feature_uncertainty_20261203/README.md)

Run from the LagRamses checkout with NumPy, SciPy and Matplotlib. The script verifies the two published vector figures by SHA-256 and reads the registered project tables. Use new output paths.

~~~sh
python provenance/tools/rar_pilot_feature_comparison.py \
    /path/to/deblok-src.tar NEW_SUMMARY.json --figure NEW_COMPARISON.pdf
~~~

## NGC 7793 outer slope with a free speed normalization

The 240″, 270″, 300″ and 390″ rings have published velocities in all three tracers. We tested whether a single positive multiplier A on each predicted speed curve can put all four speeds inside the quoted observational intervals. For measured speeds Vᵢ, quoted errors eᵢ and predicted speeds uᵢ, define t as the smallest multiplier on the errors for which |Vᵢ − A uᵢ| ≤ t eᵢ at every ring. Each ring sets a lower and upper limit on A. All four intervals first overlap at

\[
t=\max_{i,j}\frac{V_i/u_i-V_j/u_j}{e_i/u_i+e_j/u_j}.
\]

Values at or below one permit a common speed normalization within the quoted intervals. The test assigns no joint coverage probability to the intervals. It keeps the ring assignments and the shape of each mass model fixed. The THINGS errors come from the plotted bars of Bacchini et al. [Four-ring observations](../ngc7793_things_outer_20261203/README.md) · [Bacchini et al., Appendix C](https://arxiv.org/pdf/1810.03616#page=21)

| Velocity curve | QUMOND, M/L = 0.5 | Baryons + NFW, 18 photometric halo choices at M/L = 0.5 |
| --- | ---: | ---: |
| THINGS H I | 1.702 | 1.103–1.595 |
| Carignan–Puche H I | 1.004 | 0.710–0.952 |
| Dicaire Hα | 0.862 | 0.754–0.838 |

In THINGS the 240″ and 390″ rings set the two limits on A for every tested model. The middle rings permit the same normalization at the minimum t. The outer decline therefore supplies the shape constraint even though both models reproduce the three-ring curvature within the quoted error ranges. The four stored QUMOND grids give t = 1.61–1.74 at M/L = 0.5. For Carignan–Puche H I the grid choices span 0.958–1.020. Rounding the latter comparison to a binary acceptance would conceal its numerical sensitivity. [Grid and source controls](../ngc7793_photometric_halo_20261203/README.md)

The eleven stored disc normalizations span M/L = 0.4–0.8. For THINGS, QUMOND gives t = 1.39–1.86. At M/L = 0.7 the nominal halo anchored by THINGS photometry gives 0.946 and the PHANGS anchor gives 1.047. At M/L = 0.8 both nominal haloes allow all four speeds (0.804 and 0.903). The halo assignments stay fixed in the M/L scan. Each tracer measures the same galaxy, and a radial warp can change the inferred slope. A change of A alone cannot represent a radial warp. [Photometric halo assignments](../ngc7793_photometric_halo_20261203/README.md) · [Per-model scales and limiting rings](ngc7793_outer_shape.csv)

The [analysis script](../../tools/ngc7793_outer_shape.py) reads the archived scalar ring tables. To reproduce the CSV, run `python provenance/tools/ngc7793_outer_shape.py NEW_SHAPE.csv` from the science checkout.
