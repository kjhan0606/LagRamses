# Stellar motions and vertical gravity in the eight FIRE-2 galaxies

Stars in six of eight systems recover the native vertical gravity
to within half the difference from the static QUMOND prediction
in a majority of their test windows. This comparison includes
differences in the radial force. The [joint test](fire_jointstars_plan_2026-12-21.md)
allows the halo amplitude to vary. The [off-plane force comparison](fire_zforce_2026-12-21.md)
uses uniform circles at fixed height. Here we integrate over the
stars themselves, including the vertical distribution.

![Vertical Jeans estimates compared with the known gravitational moments](results/rar_fire_zrecovery_1799624/recovery.png)

[PDF](results/rar_fire_zrecovery_1799624/recovery.pdf) ·
[Host statistics](results/rar_fire_zrecovery_1799624/hosts.csv) ·
[Window and velocity checks](results/rar_fire_zrecovery_1799624/sample.csv)

The zero line is the Newtonian moment reconstructed from the simulated
stars, gas and dark matter. QUMOND uses the same stars and gas. Each
marker shows a fractional difference relative to the native moment.
Asterisks indicate MHD+. All velocities are from the original simulations.

## What was recovered?

We used the [specified stellar test](fire_stellar_jeans_plan_2026-12-21.md)
on snapshot 600. The window has half-widths of 1.5 kpc in cylindrical
radius and 3 kpc vertically. Let B denote the product of the two
taper functions. With Z the weighted mean height, set F = (z−Z)B.
We compared the mass integral of −F a_z, divided by the mass under B,
to the corresponding stationary estimate from the velocities. This
integral has dimensions of speed squared. The estimate includes both
v_z² ∂F/∂z and v_R v_z ∂F/∂R. We used peculiar velocities relative to the archived
bulk velocity. Recentring velocities on the stars inside 8 kpc changed
the median absolute fractional error from 10.92% to 10.93%.

| Host | Eligible | Within half the gap | Closer to native | Median absolute error | Median absolute model gap |
|---|---:|---:|---:|---:|---:|
| m11b | 13 | 6 | 9 | 35.5% | 85.3% |
| m11c | 13 | 13 | 13 | 8.0% | 66.4% |
| m11d | 13 | 13 | 13 | 13.1% | 109.1% |
| m11e | 13 | 3 | 3 | 17.9% | 19.8% |
| m11h | 13 | 13 | 13 | 2.4% | 55.8% |
| m11i | 12 | 12 | 12 | 6.1% | 78.7% |
| m11q | 13 | 12 | 13 | 11.5% | 39.7% |
| m11v | 13 | 12 | 12 | 10.3% | 90.4% |

We count 84 of 103 windows within half the gap, including 59 of 77
in Core. This count falls to 64 if the radial transport term is
omitted. The median of host median absolute errors then rises to 17.8%.
The simpler count of predictions closer to native gravity actually
increases from 88 to 98. Omitting transport biases the moment low
and can move it farther away from both predictions while favouring
the lower one. Using only the nearer model would obscure this bias.

The half-gap count is 77 at a vertical half-width of 2 kpc and 86
at 4 kpc. The window widths and radii share stars. No binomial
interpretation applies. In a sensitivity check we added the conditional
rms of the stellar weight fluctuations to each absolute error before
applying the half-gap criterion. This leaves 62 windows at 3 kpc and
none in m11b or m11e. The rms uses a common perturbation of a star's
weight in both the kinetic and gravitational moments and includes the
shift in Z at fixed gravity. It omits correlations between stars and
uncertainty in the force field. It is not an observational error bar.

The largest pointwise force contrast in m11b does not give the most
reliable stellar recovery. In m11e the disc orientation is sensitive
to radius. These galaxies illustrate the limits of assuming stationarity
and working with one target statistic. Temporal evolution, the frame,
finite samples and the reconstructed field all contribute to the
residual. Stellar velocities in three dimensions are available here.
Projected velocities in external galaxies require further modelling.

[Grammar 1799617](tools/rar_fire_zstars.py) checked the two derivative
terms on a periodic orbit, compared midplane fields at 160 radii and
evaluated three grids per system. [Grammar 1799624](tools/rar_fire_zrecovery.py)
checked the component sums and selected each window again. Array
indices follow the table from zero. No new hydrodynamic evolution or
observational velocity data entered these calculations.
