# Why the Group 434 gas rankings already differ at z = 99

Grammar 1778727 reproduced [1778720](../g434_seed_sites_1778720/) and
added the cross-band covariance. The two MUSIC input trees resolve
all five white noise files (L8 through L12) to the same paths.
Their checksums passed. The L8 mask matches the 15,116 positions
used in the [two later comparisons](../g434_local_sites_1778686/).
The inputs here are parent GRAFIC fields. They need not equal a
volume average of the nested initial leaf fields.

The initial gas contrasts in the selected region have correlation
−0.22796. No position occurs among the highest 152 cells in both.
At z = 65.58, 43 of those initial positions remain in the QUMOND
top set and 129 remain in the LCDM top set. Their two final sets
still have no common position. These are fixed cells, not tracers.

For a diagnostic we multiplied each QUMOND seed mode by the sign
of the product of the two signed density transfers. We left the
zero mode and Nyquist planes untouched and checked the box variance.
In the full box, the normalized cross product for 8 ≤ |j| < 16
changes from −0.3950 to +0.8179. In the selected region the total
correlation changes only to −0.22737, still with zero shared sites.
The control changes no simulation input and has no dynamical evolution.

For each field we split the Fourier lattice into eight bands, including
Nyquist planes for reconstruction. We subtract each band's mean in
the mask. For Q band i and LCDM band j the table gives their dot
product divided by the two **full** centered field norms. The complete
matrix sums to the measured correlation. In this subvolume different
bands are not orthogonal.

| Q band | LCDM band | Contribution |
|---|---|---:|
| 1 ≤ abs(j) < 2 | 1 to below 2 | +0.01415 |
| same | 2 to below 4 | −0.09056 |
| same | 4 to below 8 | −0.07073 |
| same | 8 to below 16 | −0.06632 |
| same | all | −0.22285 |
| all | all | −0.22796 |

The lowest Q band has 26 signed wavevectors and none has opposite
transfer signs. Its centered rms is 0.994 times the total Q rms.
The negative contribution comes mostly from its spatial alignment
with shorter LCDM waves in this particular mask. This is a property
of the selected volume and seed. It does not demonstrate nonlinear
mode coupling or a preference for either gravity law. The baryon-only
GR transfer remains a phenomenological input. Use the larger common
parent and independent realizations to assess sensitivity to volume.
