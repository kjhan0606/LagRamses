# Separate DDO 154 wave mesh and time-step tests

Grammar array 1766793 completed cases 3 and 4 in 7 min 58 s and
3 min 29 s. Each uses the same 20 kpc periodic box and compensated
SPARC radial seed as the prior 256³ test.

Case 3 uses 384³ cells and the original 0.5 Myr interval. The
disk and spherical 80 Myr inner speeds are 12.5435 and 13.6102 km/s.
The change in their paired difference from the initial time is
−0.2274 km/s. The disk axis ratio inside 1 kpc is 0.96558 at
80 Myr. Compared with the 256³ reference, the largest speed changes
across all sampled rings and times are 0.0853 km/s for the disk
and 0.0389 km/s for the sphere.

Case 4 retains the 256³ grid and uses a 0.25 Myr interval. The
largest speed changes are 0.00110 and 0.00106 km/s for the disk
and sphere. The disk axis ratio at 80 Myr is 0.96541. Across the
two cases the whole-box relative wave mass error is below 2.8e-14.
Both results retain the stated finite-box, fixed spherical
envelope and fixed baryonic source assumptions. No snapshots
or backups were written. The associated
[forward H I spectra](../ddo154_evolved_cube_1766795/README.md)
measure the numerical differences in the projected velocity signal.
