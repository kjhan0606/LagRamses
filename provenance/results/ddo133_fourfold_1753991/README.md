# DDO 133 fourfold gravity and projected velocity harmonics

Grammar job 1753991 ran [revision 95ae818](https://github.com/kjhan0606/LagRamses/tree/95ae8189faf6912566c993797e9f7654cb59bcc6).
The [quadrupole calculation](../ddo133_mode_forecast_1753959/README.md)
and [synthetic beam transfer](../ddo133_joint_modes_1753940/README.md)
define the reference. No measured velocities enter.

## Calculation

We extract m = 2 and 4 separately from both components of each
midplane force on 4096 azimuths. Each spherical halo changes only
the monopole. The linear pressureless disc equations use the same
pattern speed and drag for both orders and both models. For each
order m, the complex frequency is drag times Ω plus i m (Ω − Ωp).
Writing u and w for the complex radial and tangential responses, the
line-of-sight coefficients at m − 1 and m + 1 are respectively
sin(i)(w + i u)/2 and sin(i)(w − i u)/2. Angular integration in a
solid-body test checks both signs for both orders. We also reproduce
the archived third harmonic from m = 2 before adding m = 4.

The m = 4 term can directly add to or cancel the m = 2 signal
in the third harmonic. Its fifth harmonic can also enter the lower
orders through the tracer and beam. We extend the transfer matrix
to 36 coefficients and require recovery of the previous 24 by 24
block and first-harmonic edge responses. The two beams smooth the
same positive robust brightness, already convolved in the input map.
The exercise does not reproduce the observational processing.

## Precision forecast

We project out the first harmonic and four edge terms in every fit.
The [summary](products/summary.csv) and [matched rows](products/pairs.csv)
give the largest independent Gaussian standard deviation in km/s
per measured harmonic coefficient consistent with 90 per cent
optimal classification for two fixed predictions with equal priors.
Larger values indicate easier separation. The old flag reproduces
the original quadrupole cut. The weak flag requires positive
epicyclic frequency squared and a sum of the two planar velocity
amplitudes below 20 per cent of circular speed at each radius in
both models. All four columns use the same restricted subset.

* original uses m = 2 alone with measured orders 1 and 3.
* mixed adds m = 4 including fifth-order leakage into measured orders 1 and 3.
* joint adds the measured fifth harmonic.
* free5 also uses all three measured orders but removes every intrinsic
  fifth harmonic as a nuisance, leaving the combined third harmonic.

On the fine mesh 918 of 2592 paired configurations survive per halo
and beam. For robust smoothing the median threshold changes from
0.440 to 0.396 km/s for NFW and 0.380 to 0.355 km/s for DC14 between
original and joint. Yet the number reaching 1 km/s rises from zero
to 63 and 54, respectively. Allowing a free fifth harmonic leaves
56 and 51. The settings share one galaxy. A pressureless linear
response with a common pattern speed, spherical haloes and ideal
noise is conditional. The high tail requires stability checks before
selecting any observing strategy.
