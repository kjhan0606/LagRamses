# DDO 47 can retain the same inner force at different virial masses

Grammar job 1756602 completed in 7 s at 87c5905a. The [288 cases](products/summary.csv) reuse the [24 Burkert examples](../ddo47_separate_1756563/README.md). No resolved observed velocities enter this test.

For 37.4 degrees, V-band M/L 1, 512³ and seven rings at 3.03–5.29 kpc, the maximum absolute projected speed difference from QUMOND over both gas reductions is 0.4662 km/s for three continuations. The Burkert scale remains 7.071 kpc. The final mass profile follows the lower of the original Burkert and trial NFW enclosed dark masses. Mass is continuous at the join, but density can jump down. A scale radius beyond the join is only a shape parameter.

| Total M200 in solar masses | Initial c | Join in kpc | DM energy change in erg | Fraction of reference SN energy |
| ---: | ---: | ---: | ---: | ---: |
| 1.308e11 | 8.59 | 7.60 | 2.77e55 | 2.05% |
| 1.308e11 | 10.81 | 13.05 | 1.07e56 | 7.88% |
| 6.643e10 | 11.65 | 6.36 | 2.39e55 | 1.76% |

The last example uses +0.2 dex in mass relative to the stellar assignment and +0.1 dex in concentration. The central assignment (4.191e10, c = 9.73) joins at 3.92 kpc and changes the peak to 3.94 km/s. This tests a particular redistribution. Other core profiles remain possible. Blank local entries mean the crossing or endpoint test failed. A zero in preserves_inner means the join lies inside the last sampled radius.

Following the [virial estimate of Peñarrubia et al.](https://arxiv.org/pdf/1207.2772#page=2), we use half the change in dark self-binding energy. The code checks the direct integral against G/4 times the integral of (Mi² − Mf²)/r² to the equal-mass boundary. Extending the fitted Burkert law to R200 instead gives a signed change of −6.53e56 erg for the first row because outer redistribution dominates. This global difference cannot quantify heating of the inner region.

The illustrative SN budget uses 1e51 erg per 10 solar masses ejected (pm/feedback.f90), an assumed ejecta fraction 0.1 and formed mass equal to surviving stellar mass. A 40% return fraction at fixed surviving mass reduces the tabulated percentages by a factor 0.6. These estimates omit baryonic gravity, surface terms, assembly and energy losses. They establish neither an attainable coupling nor a phase-space equilibrium. A resolved hydrodynamic test is still needed.
