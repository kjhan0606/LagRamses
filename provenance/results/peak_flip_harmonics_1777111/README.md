# Short wavelengths generated from the long input alone

At z=99, use the 16 paired Gaussian boxes of 1776153, each 100 Mpc/h
across. The observable here is minus the divergence of acceleration.
Let F(L+S) denote its short Fourier coefficients for long and short
inputs L and S. Compare H = F(L) and I = F(L+S) − H. The division
is at 25 Mpc/h. The Newtonian calculation gives negligible H.
In QUMOND, H alone carries 0.861 ± 0.010 and 0.987 ± 0.005 times
the full power in integer Fourier bands [4,8) and [8,16). H and I
are correlated, so their individual powers need not add to unity.

| Change to L | Band | Median full correlation | Median I correlation | Power of ΔI / power of ΔF |
|---|---|---:|---:|---:|
| Reverse sign | [4,8) | −0.691 | 0.9998 | 0.000031 |
| Reverse sign | [8,16) | −0.930 | 0.972 | 0.000643 |
| Independent redraw | [4,8) | 0.148 | 0.931 | 0.0150 |
| Independent redraw | [8,16) | 0.0005 | −0.0034 | 0.0363 |

Each pair shares S. The ratios pool powers before division. Errors
in summary.json use a delete-one-box jackknife. For sign reversal
H changes sign by the odd symmetry of the zero-external-field solve.
The change in I is small in absolute power but can matter relative
to I itself, especially under independent redraw. The sign reversal
therefore cannot by itself measure sensitivity of the original short
structure. These are initial forces in a specified baryon-only model.
They do not establish late-time galaxy formation or an observable RAR.
