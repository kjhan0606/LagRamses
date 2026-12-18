# Spatial range of the initial QUMOND response

Grammar 1774403 sampled 128 short-mode density peaks without replacement
in each of the eight fields from 1774354. The target is the signed inward
acceleration difference F(S+L) − F(L) at z = 99, with 6.25 Mpc/h offsets.
We projected the measurement stencil through the same periodic longitudinal
projector and integrated its product with the flux difference in a sphere.
One site per field passed a full-volume comparison with direct FFT solutions
for both the true and spatially constant long field. The sign check adds
the exact F(L) to both responses. 41 of 1024 true totals are negative.

| Radius (Mpc/h) | Spatially varying field, relative L2 | Constant field, relative L2 | Wrong total signs, varying / constant |
|---|---:|---:|---:|
| 12.5 | 3.06% | 4.09% | 4 / 4 |
| 25 | 12.01% | 12.17% | 14 / 15 |
| 50 | 1.25% | 3.10% | 1 / 2 |
| 100 | 0.73% | 2.92% | 0 / 1 |

These are pooled 256³ results. A sharp spherical cut gives nonmonotonic
errors. On 512³ for the first draw the varying-field errors at the first
two radii are 16.81% and 1.65%. The truncation acts on the projected
stencil only. All Newtonian input fields already include the entire
periodic domain. These numbers cannot specify a zoom buffer, establish
cosmological convergence or predict the response at galaxy scales.
