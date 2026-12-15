# Separating radial boundary effects in DDO 133

Grammar 1754208 used 82063f7. We crossed the three inner cell centres (88, 76, 64 arcsec) with the three outer centres (186, 198, 210 arcsec). We retained the [equilibrium-scaled radial flux](../ddo133_faces_1754164/README.md), 1 arcsec radial steps, 128 azimuths and a 62.5 pc gravity grid. We fixed the step to 1/6 Myr for both gravity laws in all nine cases. No bisections were needed. The largest six-ring vector change relative to the earlier variable step counts was 0.000103 km/s. Mass and torque-corrected angular momentum residuals were below 2.3e-17.

Let D(i,o) denote the vector of six complex QUMOND minus DC14 third harmonics after extending inward by i and outward by o arcsec. For an extension from 0 to 24 arcsec we report norms of D(24,0) − D(0,0) and D(0,24) − D(0,0). The interaction is the norm of D(24,24) − D(24,0) − D(0,24) + D(0,0). These changes are vectors before taking norms. The two reported magnitudes need not sum to the combined magnitude.

At 120 Myr the inner and outer changes are 0.714 and 0.179 km/s. The joint change is 0.724 km/s and the interaction is 0.00079 km/s. The first 12 arcsec of inward extension alone changes the vector by 0.666 km/s. Extending inward by another 12 arcsec at fixed outer centre 198 arcsec changes it by 0.108 km/s. This result depends on the radial extrapolation of the fitted log density. Extending the computational domain also alters how much gas is evolved beyond the measured rings.

[Changes by law and ring selection](products/changes.csv) · [Time step check](products/timestep.csv) · [Individual harmonics](products/rings.csv) · [Conservation](products/audit.csv)
