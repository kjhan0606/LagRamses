# NGC 7793 outer rotation in THINGS

We extracted the green de Blok et al. markers and their plotted velocity errors from the vector paths in Bacchini et al. (2019), Figure C.1. All 68 ring centres match a 6″–408″ grid at 6″ intervals when the figure radius is expressed at 3.61 Mpc. We use angular radius to match the four common comparison rings at 240″, 270″, 300″, and 390″. THINGS ends before the 420″ Hα and Carignan–Puche H I measurement. [Bacchini et al., Appendix C](https://arxiv.org/pdf/1810.03616#page=21) · [de Blok et al., section 4.17 and Figure 86](https://arxiv.org/html/0810.2100)

The 68 THINGS speeds in the secondary Zenodo corpus agree with the figure to 0.000013 km/s, the numerical precision of the transcription check. The mean corpus error is 0.209 km/s and the mean plotted error is 3.750 km/s. Their largest pointwise difference is 7.565 km/s. The plotted error and the corpus column represent different numerical uncertainties. The table below uses unweighted comparisons, and the archive preserves the plotted errors for reference. [Zenodo corpus](https://zenodo.org/records/19563417) · [Extracted rings and checksum audit](summary.json)

| Curve | 240″ (km/s) | 390″ (km/s) | Speed drop (km/s) | RMS relative to THINGS (km/s) |
|---|---:|---:|---:|---:|
| THINGS H I | 117.92 | 104.13 | 13.79 | |
| Dicaire Hα | 116.50 | 101.00 | 15.50 | |
| Carignan–Puche H I | 116.70 | 100.60 | 16.10 | |
| Fixed QUMOND | 105.01 | 106.69 | −1.68 | 8.33 |
| Inner-fit NFW, four sensitivity choices | 106.89–108.17 | 118.23–121.26 | −13.09 to −11.34 | 9.30–10.05 |

The four-point residual advantage of the fixed QUMOND curve is smaller against THINGS than against the earlier velocity reductions on these same rings. The adopted THINGS curve declines in this window. De Blok et al. report that a steeper inclination decline near the outer edge could raise their inferred speeds by about 25 km/s. Bacchini et al. fixed the outer speed at 121.8 km/s in a new tilted-ring fit to the same H I data, which gave an inclination falling from about 44° to 40°. That fit tests the compatibility of an assumed flat outer curve with the data under a warp. [de Blok et al., section 4.17](https://arxiv.org/html/0810.2100) · [Bacchini et al., Appendix C](https://arxiv.org/pdf/1810.03616#page=21)

To gauge the geometry change required by the original Hα values, we hold their major-axis projected speed fixed at $V_{\rm H\alpha}\sin47^\circ$ and solve $V_{\rm model}\sin i$ for $i$ at each ring. Matching the central Hα values across 240″–420″ this way would require a change from 54.2° to 36.1° for QUMOND and from 52.0–52.9° to 30.4–31.3° for the four inner-fit NFW curves. At 420″ alone, moving the Hα speed across its quoted error gives a QUMOND inclination range of 29.2–43.6°. These are projection-only changes at fixed ring assignments, position angle, and dynamical force. A new fit to the velocity field would also change ring membership and could include non-circular motion. The results show how the inferred decline and model residuals depend on the adopted geometry. [Dicaire et al., Table 3 and Figure 5](https://arxiv.org/html/0802.2545) · [Original force comparison](../ngc7793_outer_holdout_20261203/README.md)

Use the arXiv PDF `1810.03616` with the SHA-256 recorded in [summary.json](summary.json). Run from the lagRamses checkout with PyMuPDF and NumPy installed.

```sh
python provenance/tools/ngc7793_things_outer_check.py \
  /path/to/bacchini2019.pdf \
  provenance/results/ngc7793_outer_holdout_20261203/summary.json \
  ../../data/things_corpus_19563417/rotation_curve_corpus_v7.json \
  NEW_SUMMARY.json
```
