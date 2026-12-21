# Gas accelerations at the sites with opposite force rankings

At 7,494 of 11,064 sites the two radial comparisons both favour a
larger QUMOND acceleration on the ΛCDM gas and a larger Newtonian
acceleration including dark matter on the QUMOND gas. At 27 sites
the rankings reverse in the other direction. These [measurements](results/peak_force_choice_1800731/summary.json)
motivated an exploratory test in the same volume.

For each of the two gas distributions, compute the Newtonian peculiar
acceleration vector field on the full periodic box. Compare the norm
of the vector mean in each aperture and the rms after subtraction
of that mean. The radial projection removes the mean vector, but
the QUMOND flux depends on the total Newtonian acceleration at cell
faces. A mean field here can arise both from outside the aperture
and from structure within it.

At each position compare the full QUMOND projection with two local
algebraic estimates. Use ν(y) = 1/2 + sqrt(1/4 + 1/y), where
y = |g_N| / a₀ and a₀ = 1.2 × 10⁻¹⁰ m s⁻². In the first estimate,
apply ν to each full Newtonian gas vector before projecting it.
For the second, subtract the spherical mean vector before applying
ν. Define the product as zero for zero argument. Both estimates
omit the global projection onto a potential field. They are controls
only. They do not solve the QUMOND field equation.

Use the original 0.03 dex cut at both radii. Compare all sites,
the isolated sites, the two directions of reversal together and
the sites without that reversal. Also count sites where the mean
field magnitudes agree to 0.03 or 0.10 dex at both radii. Report
the sensitivity to a match on internal rms as well. Do not infer an
external field effect from a conditional association in one box.
