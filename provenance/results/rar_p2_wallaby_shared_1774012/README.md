# DR1 spectral information at fixed mean speed and slope

Grammar 1774012 applied the same fitted straight line to both circular
speed curves in each mock draw. Each curve keeps its own residual
orthogonal to the constant and radius at the ring centres. The code
verified the shared trend and unchanged second differences before
pressure support, interpolation and beam convolution. The largest
fraction of flux with negative squared streaming speed was 0.060%.

The paired case fitted the straight line to the average of the two
curves. It reproduced all twelve baseline counts and median log ratios
from the [earlier synthetic experiment](../rar_p2_wallaby_cross_1773764).
For the independent case, the two curves supplying the line use 1536
other parameter draws. The model library and simulated data each have
768 distinct draws. The six galaxies share the earlier geometry and
correlated noise assumptions. No measured rotation velocities entered.

| Source of trend in library and test | S QUMOND | S NFW | F QUMOND | F NFW |
|---|---:|---:|---:|---:|
| Paired | 612 | 659 | 686 | 636 |
| Independent | 623 | 633 | 677 | 653 |

Counts give correct choices out of 768 surveys per family. The classifier
mixes the two stellar priors with equal weight. S and F identify constant
star formation and formed stellar mass inputs. Balanced accuracy for the
independent case was 81.8% and 86.6%. Omitting each of five distance groups
from the likelihood gave 77.0–81.0% and 79.9–86.0%, respectively. Removing
group 42847 gave the lowest accuracy under both priors. The groups differ
in size. With S input and only F predictions the independent scores were
464 and 701, so stellar assumptions can still bias the choices.

These artificial pairs test how much information the spectral components
carry when both hypotheses have the same smooth trend distribution.
Real velocities do not satisfy that condition by construction. The six
odd spectral weights per ring also encode the adopted interpolation
inside and outside the sampled interval. This experiment does not isolate
individual gas features or compare to cosmological hydrodynamic haloes.
