# Exploratory spectral compression in J130235-113803

Job 1773413 uses the same fixed six annuli, spatial weights, line widths,
beam and noise assumptions as 1773397. Six antisymmetric Gaussian pairs
with width 15 km/s at offsets 15 to 115 km/s in steps of 20 km/s replace
the full-window velocity weight. The calculation propagates the spectral
and spatial covariance across all 36 measurements. It reproduced the
previous first moments for every draw and checked direct convolution.

The equal mixture alternates stellar priors within each 1024-draw subset.
Under the beam autocorrelation and Hanning noise model, correct decisions
were 61.5% for simulated QUMOND and 65.0% for simulated NFW, with 7.1%
and 5.3% wrong. Removing the first ring gave 53.4% and 59.0% correct.
The optimistic independent-channel case gave 90.6% and 91.9% correct
using all rings. The raw simulated features remain on Grammar.

The statistic was introduced after the first-moment experiment. These
numbers test a matched simulation with fixed geometry. They cannot
establish power under real noise, model misspecification or mask selection.
No resolved observed velocity data entered.
