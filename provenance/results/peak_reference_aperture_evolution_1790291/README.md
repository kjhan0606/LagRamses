# Gas inside the registered zoom volumes at z = 99 and 48.98

Grammar 1790291 compared the calibrated QUMOND (1781089) and ΛCDM
(1781202) parent simulations at a = 0.020007157295234. Both span
100 comoving Mpc/h on uniform 256³ grids. The parents start with common
phases and primordial normalization. Their matter content, expansion
histories and transfer functions differ. The baryon-only branch uses
a GR transfer before the switch to QUMOND. See the
[calibration](../peak_reference_ic_1781020/) and
[initial compression measurements](../peak_reference_sites_1781061/).

We fixed the six pilot sites and the three samples before reading these
snapshots. We use the same periodic spheres and verify the initial gas
mass against the earlier aperture table for each centre and radius.
The smallest sphere at l_PP covers 33 parent cells centred at indices
(210, 232, 191). It is the inner region of the [L14 zoom](../peak_reference_zoom_1781057/).
The larger apertures probe the surrounding environment.

| Radius (comoving Mpc/h) | QUMOND gas mass change (solar masses) | ΛCDM gas mass change (solar masses) |
|---:|---:|---:|
| 0.78125 | +1.607e8 | +3.129e9 |
| 1.56250 | +1.250e9 | +8.400e9 |
| 2.34375 | +4.485e9 | +6.034e9 |
| 3.12500 | +1.018e10 | −2.152e8 |

The innermost contrast grew from 0.000731 to 0.004752 in QUMOND
and from 0.04955 to 0.12786 in ΛCDM. The final contrasts exceed
81.1 and 97.8 per cent of the 8192 random values, respectively.
Across those random centres the correlation of the changes was 0.142.
The mass difference uses fixed comoving apertures. It includes advection.
The initial rate used a moving window, so matching signs are descriptive.

Columns with the suffix own compare each pilot against all peaks in
its original sample. Counts in populations.csv use the initial rate
at each radius. The three samples contain 54 baryon-only peaks,
13610 ΛCDM peaks and 8192 random centres. The apertures overlap.
These estimates cannot determine halo membership or galaxy masses.
The [shell comparison](../peak_parent_shells_1790311/) tests whether the
excess is local. Both checksum manifests passed in the original run.
The artifact manifest passes here.
