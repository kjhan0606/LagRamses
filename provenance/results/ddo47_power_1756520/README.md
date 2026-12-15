# DDO 47 prospective shape separation

Grammar 1756520 at 3a1fedcd uses only [static predictions](../ddo47_outer_1756508/README.md). The outer set has seven radii from 120 to 210 arcsec. The buffered set has five from 150 to 210. For each set the triplet uses the first, middle and last radii. No velocity profile entered the comparison.

Projected speeds assume circular rotation. Adopt a planning error of 1 km/s per ring with correlation rho to the power of the index separation. Full is the covariance-weighted speed difference. Shape uses log speeds after fitting an arbitrary offset and linear slope versus radius, propagating the errors at each reference model separately. The same shape distances follow from second differences with their full propagated covariance. Triplet retains only one contrast. None of these distances measures significance in real data.

At 37.4 degrees with independent errors the outer triplet gives 0.415–0.991, all seven rings give 0.572–1.375 after removing smooth trends, and absolute speeds give 4.550–7.771. Removing the innermost two rings leaves 0.206–0.398 in shape. For rho 0.9 the outer shape distances rise to 1.388–3.442. A measured covariance model is necessary. The assumed correlation does not account for the transfer of the beam to model speeds.

The reference outer spacing misses the two-beam diagnostic at the adopted inclination. The buffered test is even less resolved. Keep DDO 47 as a feasibility candidate, with no primary velocity comparison selected. [Table](products/summary.csv) · [Configurations](products/cases.csv) · [Halo alternatives](../ddo47_halo_1756536/README.md)
