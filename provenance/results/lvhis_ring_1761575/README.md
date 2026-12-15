# Axisymmetric mass requirement for LVHIS opposing-ray matches

Use the [main integrated H I components](../lvhis_flux_1761199/README.md) with helium and the [68 common wide triples](../lvhis_origins_1761157/README.md). The four origin choices, 4 arcsec gas grid and Plummer lengths of 16 and 32 arcsec follow the [centre-subtracted calculation](../n3621_relative_1761289/README.md). Verify the NGC 3621 fields against the archive. No rotation measurements enter. The 32 arcsec beam criterion of the original sample remains unmet.

For opposing inward gas projections a and b, a common stellar acceleration s brings the pair within 0.05 dex when
`s ≥ (|a−b| / tanh(0.05 ln(10)/2) − a − b)/2`
and both total projections are positive. Take the largest requirement among eleven pairs per radius. The [linear program](../../tools/lvhis_ring.py) finds the least total mass in nonnegative, axisymmetric rings at 4, 12, 20, ... arcsec through the light aperture satisfying all three radial requirements together. Each kernel uses 2048 azimuths. Check dual feasibility, equality of primal and dual costs, positive total accelerations and the original log ratios. Test against an analytic diagonal kernel. Independent triples may use completely different stellar mass distributions.

[Trials](trials.csv) give masses divided by squared distance in units of 10⁸ solar masses per Mpc². The comparison budget uses M/L = 0.7 times the larger [W1 luminosity](../lvhis_light_1761248/README.md) from the median and clipped estimates, each increased by its own one-sector-MAD sky perturbation. This is an illustrative high-light scenario with no statistical coverage guarantee. The [summary](summary.csv) gives the extreme minimum-to-budget ratios and the number at or below unity across eight overlapping sensitivity cases. In rings.npz the r arrays are radii in arcsec, g fields are in 10⁻¹¹ m/s², k arrays are force kernels per mass unit and m arrays are example minimizing masses.

## Results

Grammar 1761575 at ed766cc6 completed 544 optimizations. The previous job 1761565 stopped at script verification before reading maps. Astropy reported the previously noted invalid floating-image BLANK keyword and celestial, spectral and date metadata adjustments. Only celestial geometry from integrated map headers and the archived gas arrays enter the force calculation. The NGC 3621 control reproduces both the projected and central fields within tolerance.

| Galaxy | Triples | Minimum mass / comparison budget across trials | Within budget |
|---|---:|---:|---:|
| Circinus | 55 | 0.00969–0.09347 | 440/440 |
| ESO 215-G?009 | 7 | 2.935–11.176 | 0/56 |
| NGC 3621 | 5 | 0.391–0.853 | 40/40 |
| IC 4662 | 1 | 1.452–2.683 | 0/8 |

Investigate Circinus foreground and background stability first. A free radial distribution is highly permissive. NGC 3621 satisfies the budget in every trial yet fails the [light-constrained test](../n3621_joint_1761535/README.md). ESO 215-G?009 and IC 4662 require more mass in this restricted ring family than the illustrative budgets supply. This does not rule out asymmetric light, other sky levels, deprojection changes, additional gas or different smoothing. No target qualifies as an independent gravity test on these data alone.

Verify with `sha256sum -c artifacts.sha256`.
