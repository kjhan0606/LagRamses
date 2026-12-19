# Early peculiar gravity at q_PP

Grammar 1791406 ran 15f8df64 at a = 0.01007596192292711. See
[the first site](../peak_zoom_dirichlet_1791405/) for the method.
Job 1791412 awaits the step 160 density analysis 1790705.

At radius 16 cells (1.458 proper kpc), the inward accelerations are
in m/s². The last two columns give signed projections of the harmonic
field onto the centred total acceleration.

| Model | Gas alone | Total | 96³ | 128³ |
|---|---:|---:|---:|---:|
| Newtonian gas | 2.7572e−15 | 2.7572e−15 | 0.6999 | 0.7000 |
| QUMOND | 2.7586e−15 | 3.5699e−14 | 0.6086 | 0.6086 |
| ΛCDM | 9.9496e−14 | 3.6642e−12 | 0.1769 | 0.1137 |

QUMOND gives 12.94 times the inward acceleration of its gas alone.
At radii 4 and 8 cells the ΛCDM gas source gives a negative flux
while the total flux is positive. Under the cosmological convention
the mean density has been subtracted. A negative gas term indicates
an underdensity. A log ratio would be undefined there.

The relative source residual for Newtonian gas in the 128³ cube is
2.58e−7. Second order reproduces both native gas fields to within
1.6e−11 in relative centred L2 norm. For ΛCDM the errors are 0.00392
at second order and 9.84e−13 at fourth order. The split for ΛCDM is
sensitive to the extent of the cube. There is no independent bound
on the absolute force error from this test. Run
`sha256sum --strict -c artifacts.sha256` to verify the archive.
