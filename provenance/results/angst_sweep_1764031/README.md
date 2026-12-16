# Deprojection sensitivity of opposing bends

Grammar 1764031 at 1f301e05 compared [192³](../angst_orient_1764027/README.md) and [384³](../angst_orient_1764028/README.md) solutions using eight S4G geometries and both stellar mass normalizations. The [method](../../tools/angst_sweep.py) keeps sky position angle boundaries fixed. The projected ellipses at 40, 72 and 104 arcsec move with the assumed geometry. The [nominal case](../angst_odd_1764021/README.md) is reproduced. Observed velocities remain sealed.

The [details](details.csv) contain signed acceleration bends in 10⁻¹⁰ m/s². The [ranges](ranges.csv) distinguish sign stability at matched settings from disjoint intervals when each model may take any setting. The gap is the distance between the nearest endpoints if positive. A negative gap indicates overlap. The [summary](summary.csv) uses the original light and gas coverage rules. All extrema are over discrete alternatives. Overlapping placements reuse the same photometry.

At 75 percent coverage two DDO 99 apertures have disjoint model ranges. The 30° wedge centred at PA 60° gives a gap of 1.321 × 10⁻¹² m/s² and the 15° wedge centred at 52.5° gives 1.142 × 10⁻¹² m/s². Their minimum circular projection factors at the central rays are 0.682 and 0.724. The second wedge is a subset of the first. This points to one region for further tests. In DDO 190 the sole disjoint pair at that cut is centred at 15° with a minimum projection factor of 0.019 and a gap of 3.59 × 10⁻¹⁴ m/s². At 50 percent coverage other angular regions contribute. None of these model ranges measures statistical significance.

Test identical sky positions and beam weighting before interpreting the separation. Pressure gradients, vertical profiles, streaming motions, asymmetric halos and measurement covariance are unresolved here.

Verify with `sha256sum -c artifacts.sha256`.
