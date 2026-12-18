# IC 1954 and the precision of angular contrasts

Grammar 1777256 used only the archived imaging predictions and geometry.
We asked how much the angular weights could improve on [the original
precision estimates](../ic1954_angular_noise_1776791/). One score must
separate every QUMOND template from every Newtonian template across the
16 cases per model on the 256 and 512 grids. Subtracting the ring mean
removes a centred spherical halo. We also remove the linear response
to radial and bisymmetric motions separately at each radius.

The table gives the largest per-ray standard deviation in km/s that
allows a gap of three score standard deviations for both geometries.
We assume a circular speed of 120 km/s in the noise calculation.
The two noise models use independent errors and the autocorrelation
of the elliptical restoring beam, respectively.

| Rings | Errors | Original weights | Achieved | Upper bound |
|---|---|---:|---:|---:|
| 3 | Independent | 0.032896 | 0.038940 | 0.038942 |
| 3 | Beam overlap | 0.065281 | 0.072903 | 0.072904 |
| 5 | Independent | 0.060285 | 0.073815 | 0.073816 |
| 5 | Beam overlap | 0.118765 | 0.153251 | 0.153254 |

Achieved values round down and upper bounds round up. For any weights, the larger of the
two variances exceeds or equals their weighted average. We drop the
nonnegative quadratic noise term, project out the unwanted harmonics
and whiten the remaining coordinates using that average. The distance
between any two convex combinations of the whitened templates bounds
the gap of every unit projection by Cauchy-Schwarz. Dividing this distance
by three bounds the allowed error. We take the tightest bound among
eleven covariance mixtures. For each trial direction we check the
smallest template gap and the full quadratic variance at both geometries.

The bounds apply to this score family and the stated toy velocity model.
They omit signal blurring, pressure support and nonlinear streaming.
Some individual radial accelerations point outward, so a circular speed
cannot represent every ray. The measurements are correlated spatially.
The exercise gives neither a detection nor a bound on a full velocity
field fit. Adding further templates to the same test can only reduce
or preserve its optimal separation. Grammar 1777267 adds the 768 grid
once the imaging calculation succeeds.
