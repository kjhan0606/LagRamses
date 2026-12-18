# Spatial variation of the external Newtonian field at z = 99

Grammar 1774412 repeated [1774403](../peak_local_response_1774403/README.md)
at identical sites. Grammar 1774418 checked the site indices, background,
external amplitude and exact response before comparing errors. The
[archive](../peak_taper_response_1774412/) includes the sampled responses.

The weight on the projected stencil is one out to R/2 and falls to zero
with a half cosine at R. We evaluated the long Newtonian field at every
point, held it fixed at the central value, or added its first spatial
derivative using centered differences one grid cell apart from the centre
on each side. In each case we subtracted the flux of that same long field
before projection. No fit to the measured responses enters these estimates.

Relative L2 error in the short-mode response across 1024 sites in eight
draws on 256³, in percent

| R (Mpc/h) | Sharp, varying | Taper, varying | Taper, constant | Taper, first order |
| ---: | ---: | ---: | ---: | ---: |
| 12.5 | 3.061 | 7.626 | 8.324 | 7.541 |
| 25 | 12.008 | 1.483 | 3.135 | 1.569 |
| 50 | 1.251 | 0.143 | 2.856 | 0.232 |
| 100 | 0.727 | 0.035 | 2.844 | 0.218 |

At R = 100 Mpc/h the 102 sites with the weakest long fields contribute
90.5% of the squared error with a constant field and 64.6% at first order.
Adding the exact long-mode force gives two incorrect total signs for the
constant approximation and zero at first order. The direct long-mode
force would itself need to be supplied in a zoom calculation.

For the same 128 positions in the first draw, the first-order error at
R = 100 Mpc/h is 0.151% on both 256³ and 512³. The corresponding constant
errors are 1.114% and 1.069%. This tests the approximation against each
grid's own full periodic answer. The small-radius results depend strongly
on sampling and the window. The paired grids share the same input band.

For subsequent early-time tests, include the spatial gradient when
approximating the long field and report weak-field sites separately.
These results concern one initial differential acceleration statistic
with GR transfer functions. The full periodic field supplies the local
inputs. The test cannot establish a sufficient simulation volume, a
physical long-wave cutoff, or accuracy during nonlinear galaxy formation.
