# Effect of moving the refinement boundary on a 14-radius shape comparison

Grammar 1776663 used the synthetic fields from 1776649 at the NGC 2403
SPARC radii between 1.57 and 2.88 kpc. Only radii and speed uncertainties
enter from SPARC. We project out a constant and a log-radius slope after
whitening the log-acceleration differences. All vectors use the same
errors linearized at the isolated QUMOND prediction. The PCHIP reference
distances reproduce 1776215. The AMR curves are sampled at the requested
radii directly, using 2048 angles.

The first prescription matches the halo to each smooth AMR solution.
The second applies the same isolated halo to both layouts and subtracts
the smooth model mismatch. For both prescriptions the halo stays fixed
during redistribution. Three noise covariances give six cases per level.

| Spacing (pc) | Norm of boundary shift / norm of isolated model gap | Norm of wide-grid error in noise units |
|---|---:|---:|
| 283 | 5.52–6.21% | 0.238–0.304 |
| 142 | 3.67–3.97% | 0.076–0.097 |
| 71 | 1.35–1.50% | 0.021–0.028 |

The isolated shape distance is only 0.540–0.665 in these units.
Moving the boundary perturbs the projected vector much less than the
three-radius contrast in relative terms. The two statistics weight
different parts of the curve. A small boundary shift does not bound
the total discretization error or establish observational discrimination.
