# Matched mesh changes in the observed pilot galaxies

Grammar 1753368 used the original six-ring selections and weights. It reproduced the projected QUMOND and NFW values separately to 2e-13 dex for every case. The NGC 2403 inputs are the 256 kpc FR02 reference fields in ngc2403_table2_1751183. The DDO 154 inputs are the twelve CB1989 ring fields from ddo154_force_grid_1753354 and the byte-matched bend archive from ddo154_force_grid_1749719. Each DDO case uses one of two photometric anchors with nine halo assignments. NGC has nine assignments. Inputs and outputs were checked on Grammar. The input manifest refers to the original analysis directory.

The signed statistic is the balanced outer minus inner bend of log10(g_Q/g_NFW). Both models share the baryon field at each resolution. Each shift column in terms.csv is the weighted change at a single radius, in increasing radius order. Their sum is the net change. The sum of absolute values measures cancellation and is not an uncertainty estimate. The last DDO comparison holds cell width fixed and doubles box size. In that case the new gap refers to the wider box.

| Pilot at nominal halo | 125 pc gap (dex) | 62.5 pc gap (dex) | Net shift (dex) | Sum of absolute shifts (dex) | Fine gap / diagonal error |
| --- | ---: | ---: | ---: | ---: | ---: |
| NGC 2403, M/L 0.5 | 0.004138 | 0.004168 | 0.000030 | 0.002771 | 0.194 |
| NGC 2403, M/L 0.7 | 0.001739 | 0.001741 | 0.000002 | 0.002300 | 0.081 |
| DDO 154, pair 1, gas height 0.20 kpc | 0.018538 | 0.019367 | 0.000829 | 0.002505 | 2.026 |
| DDO 154, pair 1, gas height 0.65 kpc | 0.013592 | 0.013960 | 0.000369 | 0.000770 | 1.460 |
| DDO 154, pair 2, gas height 0.20 kpc | 0.012467 | 0.012572 | 0.000105 | 0.002079 | 1.057 |
| DDO 154, pair 2, gas height 0.65 kpc | 0.008237 | 0.008162 | −0.000075 | 0.000664 | 0.686 |

DDO rows use the SPARC stellar anchor. All 234 matched changes preserved the sign of the paired gap, including the box controls. These repeated parameter variations are correlated. NGC 2403 at M/L 0.7 spans −0.000933 to +0.004998 dex across the nine fine-grid haloes. The near cancellation of the individual shifts is partly expected because the balanced weights remove smooth trends. It cannot certify the convergence of individual ring accelerations.

DDO 154 pair 1 is the stronger of the two DDO contrasts in the nominal cases. At 0.20 kpc height its 250 to 125 pc net change is +0.000327 dex, smaller than the subsequent +0.000829 dex. The fine-grid shift from changing thickness is about 0.00541 dex. Thus no monotone convergence order follows. A thinner disc and the nominal halo give about two independent-error units of model separation. This is neither a model preference nor a discovery significance. The pilot pairs share rings. Pressure support, beam response, source geometry and velocity covariance must be propagated in a comparison with data. The NFW profiles are prescribed and the reference grids are static. This audit does not validate evolving AMR or hydrodynamic zoom predictions.
