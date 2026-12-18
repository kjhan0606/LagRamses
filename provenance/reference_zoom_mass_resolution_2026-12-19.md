# Mass resolution and the galaxy particle target

The calibrated Lambda CDM IC configuration in
`results/peak_reference_zoom_1781057/l/work/music.conf` uses a comoving
box of 100 Mpc/h, h=0.6736, Omega_m=0.315 and Omega_b=0.0493017.
For a level L GRAFIC hydro load, `patch/lagRamses/init_part.f90` assigns
each CDM particle a code mass `(1 - Omega_b/Omega_m) / 2**(3*L)`.
Converting with `rho_crit = 3 H0**2 / (8 pi G)` gives the following
planning values for L14. The calculation uses
G=6.67430e-11 m^3 kg^-1 s^-2, 1 Mpc=3.0856775814913673e22 m,
and 1 solar mass=1.98847e30 kg.

| Quantity | Value |
|---|---:|
| Initial high-resolution CDM particle mass | 2.48905e4 solar masses |
| Mean baryonic mass per L14 comoving cell | 4.61857e3 solar masses |
| CDM mass in 1,000,000 L14 CDM particles | 2.48905e10 solar masses |
| Total mass at the cosmic baryon fraction for that CDM mass | 2.95091e10 solar masses |

The total-mass entry is only an illustration based on the cosmic
fraction. It is not a minimum halo mass: an individual evolved halo can
have a different baryon fraction and can contain lower-resolution
particles. Likewise, the L14 gas entry is an initial mean cell mass,
not a fixed gas-particle mass or the stellar particle mass.

The 8,650,752 CDM positions checked in the initial aperture in 1781057
sum to about 2.15322e11 solar masses at the L14 particle mass. The
aperture is an initial patch and does not prove the membership, mass,
or high-resolution particle count of any final galaxy. The full startup
1781289 also counts particles across the entire mixed-resolution box,
not within a final halo.

Measure membership and contamination after the parent and the zoom reach
the selected epoch. Report the high-resolution CDM count and mass in a
specified halo or galaxy aperture, and report stellar particle and gas
cell counts separately. A QUMOND run without CDM cannot meet a CDM-particle
count by construction. Compare the stellar sampling, gas resolution,
and gravitational convergence at common physical radii rather than
equating a cell count with a CDM-particle count. The user's requested
million-particle target must be assessed for the actual formed galaxy,
with the counted species and aperture stated explicitly.
