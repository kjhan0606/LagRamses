# How much does the small-scale random draw affect the gas inputs?

The [variance split](results/peak_r2_bands_1799709/summary.json)
measures structure within parent cells, including gradients in the
coarse field. To isolate sensitivity to the random draw, use the
same parent noise and replace only the three refinement seeds by
2026122109, 2026122110 and 2026122111 in both calculations.
Keep the original transfer files, geometry and normalizations.
Use one paired repeat and do not evolve these auxiliary fields.

Compare each repeat with the original GRAFIC fields at all 3,662,336
selected fine positions. For each field subtract the local volume mean.
Group the samples by parent. Compare both parent means and within-parent
departures. Report the rms change relative to the original rms,
the cosine and the mean square change divided by twice the average
of the two variances. The last statistic approaches the fraction
sensitive to the draw for uncorrelated, equal-variance random
components on a fixed background. A single pair cannot measure its
sampling error or the scatter among galaxies.
