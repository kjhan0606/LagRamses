# Fixed filters for six WALLABY pilot galaxies

Grammar 1775550 tested the [trend exchange](../rar_p2_wallaby_swap_1775538/)
with a single filter for each galaxy and method. The first 768 draws
train the filters and the other 768 supply the tests. Both sets use
the same six pilot maps and model families. These draws have appeared
in previous experiments. They provide no independent galaxy validation.
The job used intensity and channel count maps and synthetic velocities.

We pool both stellar prescriptions with equal weight. In coordinates
whitened for spectral noise we add the pooled variation about the
training means to the unit covariance. We whiten again with this sum
and remove changes in the mean spectra under exchanges of the fitted
linear trends. The neutral version also projects out the three mean
straight controls relative to the midpoint of the model means.
These constraints apply to pooled training means only. We verify the
constraints and map the filter back to the original noise coordinates.

The projection of the training midpoint perpendicular to the filter
estimates rotation sign. For Gaussian noise this projection and the
linear score have independent noise. We sum over every combination
of correct and incorrect sign estimates and integrate the remaining
Gaussian error analytically. The sign estimator assumes an antisymmetric
response to rotation reversal as in the earlier DR1 mock likelihood.
Each filters.npz array contains the weight vector, the sign vector
and the repeated midpoint offset. The key index follows the candidate
table. The job reproduced archived spectral first moments for both
halves of the draws. Astropy warned of legacy PC keyword spelling.

## Mean correct-choice probabilities with equal class weights

| Training constraint | Test | Constant SFR | Formed mass |
|---|---|---:|---:|
| Trend exchange | Original | 68.15% | 71.01% |
| Trend exchange | Exchanged | 67.51% | 71.92% |
| Also straight controls | Original | 50.30% | 56.03% |
| Also straight controls | Exchanged | 56.30% | 53.83% |
| Also straight controls | Original without group 42847 | 50.40% | 53.04% |

On the original straight controls the first filter chooses QUMOND
with probability below 0.1 per cent for either input trend or prior.
The second filter chooses it with probabilities from 45.05 to 53.80
per cent. In transfer.csv straight_q and straight_h both report the
probability of choosing QUMOND. They identify which line supplied the
control in each column. A straight control has no true gravity label.

The first filter responds strongly to the absence of curvature. The
second deliberately discards some genuine model information to limit
this response. Its performance varies with the assumed stellar population.
Neither result supports choosing a gravity law from these pilots. No
velocity unblinding or galaxy removal follows from this diagnostic.
