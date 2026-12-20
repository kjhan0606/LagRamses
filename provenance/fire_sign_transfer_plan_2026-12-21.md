# Does the m11b sign calibration transfer to the other FIRE-2 hosts?

Use the [previous measurement](fire_m11b_sign_2026-12-21.md) at
7.75 and 10.25 kpc. We have seen the other galaxies' velocity and
force profiles. The new test concerns the transfer of the error
model across different gas distributions. These galaxies supply no
blind test of their rotation curves. Record all [eight hosts](fire_halo_limits_2026-12-21.md).
Exclude m11i from the pair because its outer count is below 100.
Separate the Core and MHD+ results. Keep irregular views in the
measurement test. Report the previous regularity flags separately.

Freeze the threshold at the 2.5th and 97.5th percentiles of the
conditional Gaussian mixture for the m11b null injection at 55 km/s.
Use all eight m11b views for testing other hosts. Each host contributes
eight views at 60 degrees, 128 trials, a 1 or 2 kpc beam, and peak
signal to noise of 30 or 100. Give each host equal weight when
summarizing. Keep missing measurements. Check the previous m11b
measurements and the six published velocity fits per view.

Use the same fitted geometry and thin disc image correction as before.
Project the native gas, circular velocities from both gravity fields
and three constant accelerations corresponding to 40, 55 and 70 km/s at
9 kpc. The main outcome is the frequency of false signs for 55 km/s
at S/N 100. Record separately the incidence of either direction in gas
and in both circular controls. Hold the geometry fixed at the true value
in a second reduction to diagnose the influence of the geometry fit.

Test an additional estimate of the variance. The original conditional
variance uses only noise in the unnormalized first moment. Add the
linear response to the flux in the two velocity denominators. Estimate
the amplitude by fitting a common scale to the two projected null
speeds. Keep the image response and geometry fixed in this derivative.
Use the ordinary two-sided 95% threshold for this diagnostic. Selection,
finite thickness and errors in the fitted geometry can invalidate its
coverage. The null injections determine whether it helps.
