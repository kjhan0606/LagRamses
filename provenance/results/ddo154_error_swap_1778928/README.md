# DDO 154 velocity and uncertainty swaps

Grammar 1778928 ran revision 29c171ac. The original wrapper used the parent analysis completion label and captured empty stdout in report.txt. The numerical output is swap.csv. The wrapper now uses a distinct label and omits that empty file.

The two contrasts share seven rings from 120 through 300 arcsec. The source fields use 62.5 pc cells in a periodic 64 kpc box. Each comparison uses one of 18 fixed halo assignments across both contrasts. CB denotes CB1989. Rotation and circular denote the Iorio speeds before and after pressure correction. The circular data are primary. Rows that combine different sources of speeds and errors are sensitivity tests only.

D_min and D_max span the QUMOND to NFW separation over the assignments. D_obs columns give the corresponding distances from measured contrasts. The code propagates independent speed errors through the logarithm to first order and includes covariance from shared rings. All six unmixed cases reproduce [the preceding distances](../rar_pilot_algebraic_1778919/joint.csv).

For box columns, t is the smallest simultaneous bound on the magnitude of each velocity change in units of that ring's quoted error. A single adjusted velocity per ring must reproduce both model contrasts. The exact shift in log acceleration ranges from 2 log10(1 − t e/v) through 2 log10(1 + t e/v). The projected box is a polygon whose edge directions are columns of the two-row weight matrix. Bisection tests every supporting normal. A separate linear program checks feasibility just above the bound, including rechecking the inverse velocity transformation. No distribution of errors is assumed for this interval calculation.

At 0.20 kpc the CB separation of 3.00–3.55 changes to 3.03–3.59 with circular speeds alone and to 0.51–0.61 with circular errors alone. The actual circular data give 0.52–0.62. Thus quoted widths dominate the change in model separation. The central speeds can still change the ranking of observed residuals.

With Iorio circular data the QUMOND interval multipliers are 0.238 and 0.146 at 0.20 and 0.65 kpc. The corresponding NFW ranges are 0.092–0.128 and 0.115–0.144. Every prediction can match the two contrasts with changes below one quarter of each quoted error. The witnesses may differ between models. This result applies only to the two projected features, not to all seven absolute speeds. It gives no rejection probability. Source and kinematic data share observational inputs. The fixed halos cannot substitute for hydrodynamic predictions.
