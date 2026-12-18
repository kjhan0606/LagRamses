# Gas transport in the l_PP initial conditions

Grammar 1775380 (adb09c0d) used the [paired fields](../peak_pilot_zoom_1775366/README.md)
at z = 99. The same parent voxels were subdivided at every level. Each
volume moves with its own mass-weighted mean gas velocity. The rate
is the time derivative of the volume-averaged density contrast per Myr.
We checked the volume integral of the centred divergence against a sum
over exterior faces and reproduced the parent masses and rates in 1774990.
All stencil neighbours used in the zoom are inside the marked region.

| Input | Radius (Mpc/h) | Parent rate | L8 / parent | L9 / parent | L10 / parent |
|---|---:|---:|---:|---:|---:|
| Baryons for QUMOND | 0.78125 | 1.08324e−5 | 0.99992 | 1.00021 | 1.00027 |
| Baryons for QUMOND | 1.56250 | 1.08058e−5 | 0.99992 | 1.00021 | 1.00027 |
| LCDM | 0.78125 | 2.38052e−3 | 0.97136 | 1.02567 | 1.04649 |
| LCDM | 1.56250 | 1.02074e−3 | 0.98061 | 1.02880 | 1.04237 |

Both rates stay positive. Added small-scale modes and the discretization
of the flux both change with level. These ratios describe initial fields
and cannot establish convergence of subsequent gas accretion.
Run sha256sum -c artifacts.sha256 in this directory.
