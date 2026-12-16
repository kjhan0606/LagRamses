# DDO 154 slope recovery with noisy auxiliary information

Grammar 1763297 at 317eccb6. Use the [same six synthetic discs](../ddpartial_1763262/README.md), spectral wings, pressure term and energy-limited halo fits. The [code](../../tools/ddprecision.py) varies only the information used to condition the projected slope decision. It checks all four class rates for every one of the 1440 limiting cases in the previous slope experiment.

## Measurement assumptions

[Read et al., Table 2](https://academic.oup.com/view-large/62757949) list a stellar mass of (0.835 ± 0.200) × 10⁷ solar masses at 3.70 Mpc. Scale the central value and uncertainty by (4.04/3.70)². The central value matches our Zhang template. Treat the quoted uncertainty as a Gaussian standard deviation in linear mass, about 2.38 × 10⁶ solar masses. Apply the same absolute error to all three templates or double it as a stress test. This extrapolation is an assumption. The three normalizations differ systematically and have no shared calibrated likelihood.

[Banerjee et al.](https://academic.oup.com/mnras/article/415/1/687/989785) solve for a radially varying H I half width at half maximum under hydrostatic equilibrium. This does not supply an independent error bar for a constant exponential scale height. Test Gaussian errors of 0.05, 0.10, 0.20 and 0.30 kpc on the latter as hypothetical precisions. Do not impose a halo-dependent thickness estimate on the QUMOND templates.

## Decision and checks

Map each noisy measurement to the nearest template in linear units, placing boundaries midway between templates. Integrate Gaussian probabilities over these intervals, including the unbounded end bins. Assume independent measurement errors conditional on the true disc. No information gives a single shared label. Exact information returns the true label. In [channels](channels.csv), true indices run over 0.20 then 0.65 kpc, each in SPARC, Zhang, KINGFISH order. Reported indices use the same order with unmeasured axes omitted.

For each reported label, use equal prior template weights multiplied by the reporting probabilities. Orient the scalar score by the difference in weighted training means. Derive the same midpoint and percentile cuts as in the pilot, interpolating weighted empirical quantiles at cumulative weight midpoints rescaled to [0,1]. For each true disc average the four test rates over possible reports before applying the 80 percent correct and 5 percent wrong criteria to both gravity classes. The [cases](cases.csv) share noise draws. The [summary](summary.csv) counts 72 correlated settings per row. The discrete template experiment cannot measure the actual thickness or the success rate in a galaxy population.

## Passing settings at the quoted mass uncertainty

| Work ceiling | No height | 0.30 kpc | 0.20 kpc | 0.10 kpc | 0.05 kpc | Exact height |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1% | 32 | 35 | 38 | 46 | 48 | 48 |
| 3% | 18 | 23 | 27 | 29 | 30 | 30 |
| 5% | 2 | 6 | 14 | 19 | 17 | 17 |
| 10% | 0 | 0 | 2 | 13 | 14 | 14 |
| 20% | 0 | 0 | 0 | 9 | 11 | 11 |

At a 5 percent work ceiling and 0.10 kpc height uncertainty, the 19 passes split into 11 Zhang, 8 KINGFISH and zero SPARC. The median weaker-class recovery is 59.0 percent. Doubling the mass error gives 20 passes but lowers that median to 51.9 percent. At 0.20 kpc both mass errors give 14 passes. Counts need not increase monotonically with precision because each measurement channel changes the class thresholds and the decision criteria are discrete. There is no basis here for an optimal precision or a universal cutoff. The two widely separated heights make nearest-template reporting particularly optimistic for small errors. A continuous flaring profile remains untested.

Verify with `sha256sum -c artifacts.sha256`.
