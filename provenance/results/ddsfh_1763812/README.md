# DDO 154 core work against nested stellar formation intervals

Grammar 1763812 at 47f048dd. [Zhang et al. (2012), Tables 1 and 3](https://arxiv.org/pdf/1111.3363#page=17) give a present stellar mass of 8.35 million solar masses at 3.70 Mpc, a mean rate over 13.7 Gyr of 0.001131 solar masses per year, and recent-to-lifetime rate ratios of 3.82 ± 0.83 and 0.91 ± 0.17 for the last 0.1 and 1 Gyr. The [calculation](../../tools/ddsfh.py) multiplies the mass and rates by (4.04/3.70)². This recovers the [earlier stellar normalization](../ddjointmass_1763220/fits.csv). The intervals overlap and must not be added. The ratios share a denominator. Their quoted shifts are applied separately at a fixed lifetime rate.

The [work table](costs.csv) recovers the energy for each existing [fitted halo](../ddflarefit_1763421/README.md) from its reported fraction times 10⁴⁹ erg per solar mass times present stellar mass divided by 0.6. Divide this fixed energy by 10⁴⁹ erg per solar mass times the mass formed in each interval. This is an illustrative prompt supernova budget. The [recovery counts](../ddanchor_1763782/README.md) use the same fitted halos and the Zhang normalization in both training and testing. No optimization or selection is repeated at the revised fractions.

The [photometric history](history.csv) gives 18.47 million solar masses formed over the lifetime and 9.96 million remaining. Together these imply 46.1 percent effective mass return, compared with the original illustrative 40 percent assumption. The same inferred endpoint work thus takes a smaller fraction of the lifetime energy.

For the flared halo selected at the original 5 percent ceiling, the core scale is 3.258 kpc and the required work is 8.293 × 10⁵⁴ erg. The fitted speed RMS is 1.969 km/s. The slope test passed in 3 of 12 natural and 0 of 12 robust settings.

| Formation interval | Formed mass in solar masses | Required fraction | Range shifting only the reported birthrate ratio |
|---|---:|---:|---:|
| 0.1 Gyr | 515,093 | 161.0% | 132.3–205.7% |
| 1 Gyr | 1,227,053 | 67.6% | 56.9–83.1% |
| 13.7 Gyr | 18,473,214 | 4.49% | fixed reference |

Under this prescription stars formed over the last 100 Myr alone could not supply this particular transformation even with complete coupling. The lifetime reservoir is sufficient in energy if 4.49 percent can reach the halo. Neither condition dates the core or determines the realized coupling. Stellar lifetimes, the initial mass function, gas outflows, potential fluctuations and the evolving halo require separate constraints. These global photometric averages cannot resolve bursts. The original fit retains the SPARC radial shape at the Zhang mass.

Verify with `sha256sum -c artifacts.sha256`.
