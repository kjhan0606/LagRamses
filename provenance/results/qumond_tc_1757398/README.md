# Step minima at the end of tight coupling

Grammar 1757398 ran two isolated, sparse replays at fc1a089e.
The first log for transfer index 2936 puts the switch at the
[previous failure](../qumond_dverk_1757383/README.md) time
1.4134762298355896 Mpc. At transfer-only tight-coupling restart,
ind = 2 sets DVERK option c(3). All other options start at zero.
Changing the minimum allowed step from the original default
7.577 × 10⁻⁷ Mpc to 10⁻⁹ or 10⁻¹⁰ Mpc allowed the same error
tolerance of 1.83156 × 10⁻¹⁰ to be used.

Both runs reached the requested epochs on all five selected modes.
The density and Newtonian velocity transfers at z = 99 agree exactly
at CAMB output precision, including at 598.394 and 600.736 Mpc⁻¹
on either side of the level 12 Fourier corner. This identifies a
numerical minimum-step restriction. Two smaller minima can allow
the same accepted steps, so agreement does not test tolerance
convergence. No unmodified run at each of the four lower modes
was tested for failure here.

The sparse executable stops before any code can use a partially
filled table. A full-grid study must restore the complete transfer
loop, check these five entries against the coarse solution, and
compare both sampling and tolerance at fixed thermal start.
These GR transfers are conditional inputs for a baryon-only
cosmology with a cosmological constant.

[Samples](summary.txt) · [Column names](columns.txt) ·
[Patch relative to the diagnostic build](restart.patch)
