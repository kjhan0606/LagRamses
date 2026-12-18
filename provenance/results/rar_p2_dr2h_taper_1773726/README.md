# J130235−113803 under a smooth reduction in dark matter density

Grammar 1773726 reproduced the six-ring [baseline](../rar_p2_dr2h_shape_1773557)
for both stellar priors. Each case used the same 1024 pairs per prior.
No observed rotation speeds entered. We varied only the halo term.

Spherical shells outside the outer ring exert zero force inside it.
We verified that cutting off an NFW profile at that ring gives identical
enclosed masses at all six radii. To test sensitivity to mass loss *inside*
the measured disc, we multiplied the NFW density by 1 / [1 + (r/t)²].
The input halo normalization and scale radius stayed fixed. We integrated
the density up to each ring or the original virial boundary, whichever
came first. Quadrature with 64 and 96 nodes agreed within 1e−10 in relative
terms. The infinite-t limit recovered the analytic NFW enclosed mass.

Here R is the outer ring radius. The mass column gives the median ratio
of enclosed dark mass at R to its original value. The two accuracy columns
give the mean ideal probability of choosing the correct member of a known
pair with equal prior probabilities. For the last column we subtracted a
straight line from the intrinsic speed difference and preserved the pair
midpoint before modelling the beam, gas streaming and channel response.

| Stellar prior | t/R | Mass ratio | All six rings | After linear removal |
|---|---:|---:|---:|---:|
| Constant SFR | ∞ | 1.000 | 87.29% | 56.94% |
| Constant SFR | 2 | 0.914 | 88.85% | 57.54% |
| Constant SFR | 1 | 0.747 | 91.95% | 58.23% |
| Constant SFR | 0.5 | 0.481 | 96.32% | 56.31% |
| Formed mass | ∞ | 1.000 | 91.23% | 58.44% |
| Formed mass | 2 | 0.918 | 92.43% | 58.24% |
| Formed mass | 1 | 0.758 | 94.68% | 57.80% |
| Formed mass | 0.5 | 0.498 | 97.70% | 57.17% |

The largest reduction raises the median rms speed difference from
10.59 to 20.34 km/s and from 12.99 to 22.10 km/s. After linear removal
it falls from 1.68 to 1.32 km/s and from 2.53 to 2.09 km/s. A broad
radial trend accounts for most of the increased separation.

These profiles are sensitivity tests. We have no orbital constraint
on t and have not simulated stripping, changes to the baryons, or halo
relaxation. The ideal probabilities assume known nuisance parameters.
They cannot be used as classification probabilities for this galaxy.
