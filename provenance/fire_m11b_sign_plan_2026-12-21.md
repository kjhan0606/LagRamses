# Can a projected rotation curve establish the sign of a radial acceleration change?

We have seen the [m11b contrasts](fire_m11b_crossing_2026-12-21.md) and
[earlier projected measurements](fire_observed_contrasts_2026-12-21.md).
The sign of a fitted difference is a weaker requirement than a detection
of either sign. A classifier can also favour a model when the recovered
sign is inconclusive. Test these distinctions in the same galaxy.

Use 7.75 and 10.25 kpc as the primary pair. Only this pair maintained
an effective separation of 2 kpc across the earlier gas windows.
Report 7.75 to 9.75 and 8.25 to 10.25 kpc as sensitivity checks.
Use the same 0.5 kpc rings, geometry fits, coverage rules, correlated
noise draws, beam widths and neutral mass weights as before.

Inject a constant radial acceleration through V = 55 sqrt(R/9 kpc)
in km/s at each true gas radius. This null tests false signs. Compare
the native motions, circular speeds from the total and QUMOND ring
profiles, and rotation proxies from the local inward force at the gas.
Where a local force points outwards, exclude that element from both
local controls and quantify the excluded weight. Preserve all elements
in the original controls. A local radial speed proxy does not describe
a three-dimensional orbit or the evolution of the gas.

Use the difference V_out − k V_in. In the first test k is the square
root of the radius ratio. In the second, use the ratio predicted by
passing the null law through the beam on the inferred thin disc.
A third control uses the ratio of the known projected null signals
at the same fitted geometry and with the same flux denominators.
It checks noise propagation and cannot be used on an unknown galaxy.
Use signed first moments and fixed photometric cuts. Do not condition
on a positive noisy speed when testing the linear difference. Reproduce
the earlier log contrasts wherever both speeds were positive.

For each brightness realization propagate the full spatial covariance of
the first moment to the difference. Count rises, declines and unresolved
cases at the two-sided 95% Gaussian threshold. Measure both tails under
the null. The variance is conditional on the brightness map. It omits
the effect of errors in the light distribution and geometry on the mean.
Compare the observed frequencies with the conditional Gaussian integral
averaged over brightness realizations. Report missing fits. The noise
model and eight views refer to one known simulated galaxy.
