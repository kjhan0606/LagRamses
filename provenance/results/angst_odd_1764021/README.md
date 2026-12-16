# Opposing force bends in two blind dwarfs

Grammar 1764021 at 8abb0fdb reads the [field arrays](../angst_field_1763985/README.md), [sky coverage](../angst_support_1763907/README.md) and [halo grid](../angst_halo_1763999/README.md). No observed kinematics enter. This exploratory statistic works in acceleration, in units of 10⁻¹⁰ m/s².

For each pair take half the difference of the inward radial accelerations at opposite rays. Subtract the mean of this quantity at 40 and 104 arcsec from its value at 72 arcsec. The [code](../../tools/angst_odd.py) checks cancellation of a constant frame acceleration, linear radial drift and a centred spherical halo. The cancellation applies before conversion to speed. Average complete rays in equal disc-angle steps within fixed sky wedges for the adopted geometry. Photometric coverage determines eligibility only. The statistic does not simulate the beam or missing velocity data.

The [angles](angles.csv) include all wedges. The [summary](summary.csv) compares QUMOND minus baryons plus NFW, using RMS across eligible pairs within each sector placement. It omits empty selections. Stable counts refer to signs shared across three meshes at the stated M/L and the other M/L on the fine mesh. The sky05 column uses the larger absolute sky response per wedge on the base grid at M/L = 0.5.

At the 50 percent coverage cut and M/L = 0.5, DDO 99 has RMS 0.01337–0.01897 across placements and grid refinement changes of 0.00070–0.00173. DDO 190 has RMS 0.00346–0.00474 and changes of 0.00037–0.00076. The 24-sector DDO 190 wedge at 142.5 degrees changes sign with M/L. DDO 99 has large differences near sky angles 60–75 degrees, where the minimum circular projection exceeds 0.54. Wedges overlap across placements and cannot be counted as independent trials. At 75 percent coverage several placements have no surviving pairs.

For each selection the test shifts a single spherical halo by 4 or 8 arcsec in the disc plane in 24 directions 15 degrees apart for each of nine halo cases. The shift amplitudes are sensitivity choices. The minimum residual RMS across these 432 cases exceeds 98 percent of the centred RMS for DDO 99 at 50 percent coverage and both stellar normalizations. The test holds the baryon centre fixed. A geometry change, lopsided halo, gas flow or uneven beam weighting can have a different effect. Test these before unsealing any velocities.

Verify with `sha256sum -c artifacts.sha256`.
