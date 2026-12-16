# Two-epoch dust inputs and the BIMOND summed force

Grammar 1764833 reused the verified coupled lagCAMB histories from
1764167. The analysis pins lagCAMB revision dcff078. Two wavenumbers,
two signs of the interaction, and two endpoints give eight cases.
The calculation holds the initial radiation coordinate and rate
and the initial relative spatial volume and rate fixed. Each new
test adds the counts, coordinate drifts, or both from the immediately
preceding stored time. The current and past rows are scaled by
their Euclidean norms in the archived initial basis. The force
residual and input sensitivity are divided by the original force
row norm in the same basis.

With current counts and drifts alone the residual fraction is
4.19–28.89 per cent. Adding the previous drifts reduces the residual
to 0.0257–0.105 per cent at all three tested singular-value cutoffs.
The corresponding worst-direction gain from the row-normalized
data error in L2 is 140–810. Adding the previous counts alone gives
gains of 2.75–6.10 million when retaining all six resolved directions
at the 10⁻²⁰ relative singular-value threshold. At the 10⁻⁵ cutoff
the count rows leave essentially the current-only result.

Adding the previous counts and drifts gives rank eight on the
subspace admitted by the four exact initial constraints. The
uncut residual lies below 1.5 × 10⁻⁶⁴ in the linear algebra of the
archived rows. The minimum retained singular value is between
7.13 × 10⁻¹⁴ and 2.86 × 10⁻¹². The gain is 7.81–17.33 million.
At the 10⁻⁸ and 10⁻⁵ cutoffs the combined history gives the same
residual and gain to the quoted precision as the previous drifts
alone. The tiny uncut residual measures interpolating the supplied
basis and does not bound the physical force error.

The gain depends on the input units and the adopted basis norm.
A stable primordial subspace or a physical distribution of current
errors has not been selected. This finite-interval result does
not initialize a cosmological BIMOND model in lagRamses.
