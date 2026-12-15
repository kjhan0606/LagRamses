# NGC 1744 halo rotation at fixed endpoint

Grammar 1759139 completed 392 isothermal gas integrations using 9d6bd16f on eight CPU cores. The [driver](../../tools/ngc1744_inertial.py) reads the Newtonian plane and NFW monopole. Neither a QUMOND force nor a measured velocity sets a halo coefficient. This follows the [fitted halo stress test](../ngc1744_oval_1758197/README.md) and uses its shell kernel and the same NGC 1744 maps.

Use a single radial zone from 64 to 256 arcsec. The density perturbation is the shell-average density times A sin²θ cos[2(φ−α)]. The eight endpoint angles are 0 through 157.5 degrees in increments of 22.5 degrees. The contrast A takes 0.1, 0.2 and 0.3. Each shell conserves mass. At maximum contrast the upper bound on the local fractional perturbation is 0.30 (64.5/64)³ < 1. This grid tests sensitivity and does not represent cosmological frequencies.

The baryonic pattern rotates at 10 km s⁻¹ kpc⁻¹. At 60 Myr the halo has angle α in the disc frame. At earlier t its disc-frame angle is α + (Ωhalo − Ωdisc)(t − 60 Myr). Compare a stationary inertial halo and a corotating one. The driver verifies this transformation in both frames at the beginning, midpoint and end. Both forcings have the same 5 Myr turn-on. The endpoint force matches at fixed A, α and stellar reconstruction. Gas histories can differ.

The four stellar reconstructions each use 48 and 96 nominal steps per 10 Myr and a spherical control. The grid has 2 arcsec radial spacing and 128 azimuths. Damping is half the local circular frequency. The [solver](../../tools/rar_annulus.py) uses a prescribed potential, closed annulus and isothermal tracer with sound speed 8 km/s. No live halo or gas self-gravity evolves. The projected rings use evolved gas density as weights. Only the H I density quadrupole enters error2.

[Endpoint predictions](products/rings.csv) · [Time integration checks](products/checks.csv)
