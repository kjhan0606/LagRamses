# Odd acceleration modes in NGC 3351

Grammar 1764312 at 16f843e9 reads the archived [reference fields](../tgrid3351_1764262/README.md). It uses no kinematics. The target is the odd part under a half-turn of the radial acceleration difference QUMOND minus baryons plus a centred NFW halo. The bend uses weights (−0.5, 1, −0.5) across the three radii. A constant acceleration cancels.

For each odd m, perturb the NFW density by a fractional term proportional to sin(theta)^m times the real part of a complex coefficient times exp(i m phi), where theta is polar angle. The radial envelope is a single sin² arch between the first two radii and zero elsewhere. The spherical mean stays fixed. The [code](../../tools/tharm3351.py) integrates the interior and exterior multipoles for the potential, checks the radial derivative by finite differences and recovers the monopole NFW force. It fits each retained harmonic of the bend exactly. [Mode amplitudes](modes.csv) use acceleration units of 1e-10 m/s². The sum of fractional density amplitudes below unity guarantees positive density. Larger bounds are inconclusive.

On the fine grid with CO, [fits](fits.csv) through m=9 require bounds 0.396–0.429. They leave 55.7–58.8 percent of the bend RMS and increase the residual of the unfitted outer minus inner odd contrast to 145–151 percent of its unperturbed RMS. The same three rings enter both contrasts. These are algebraically orthogonal combinations with no assumption of statistical independence. This result tests a restrictive radial profile.

The [transfer table](transfer.csv) compares a truncated source bend against the full destination field. Full change uses destination RMS for normalization. With CO the raw pattern cosine between base and fine is 0.955–0.963 but the relative field change is 0.278–0.308. Angular alignment alone cannot establish convergence. Density fits use model predictions, provide no equilibrium or occurrence probability, and do not validate the observed dynamics. Keep this galaxy in the methods sample.

Verify with `sha256sum -c artifacts.sha256`.
