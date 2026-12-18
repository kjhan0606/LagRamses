# Opposite directions in IC 1954 under a uniform frame acceleration

Use the nominal CO mass at three radii, 40, 72 and 104 arcsec. For
each of four geometries, combine the 512³ and 768³ grids at 64 kpc
with the 768³ grid at 96 kpc. The test uses only baryonic Newtonian
accelerations and checks the sampled frame against both raw rays.

Write the two inward accelerations as m ± d. A common accelerating
frame c changes d to d + u·c in direction u. A match within D dex on
positive accelerations requires m > 0 and |d + u·c| ≤ m tanh(D ln(10)/2).
Intersecting these intervals over all radii and grids gives one strip
per direction. A maximum overlap of nonparallel strips contains an
intersection of two boundary lines. Single strips are also tested.
A separate linear program minimizes the worst fractional mismatch.
Frame vectors use 1e-12 m/s². Example vectors demonstrate feasibility
only. Fitting c to the desired matches would bias an observational test.

| Centre and orientation | Raw matches at 0.03 dex | Most matches with one free frame | Smallest tolerance for all nine |
|---|---:|---:|---:|
| S4G, H I | 4 | 6 | 0.03552 dex |
| S4G, infrared | 1 | 7 | 0.03765 dex |
| Survey, H I | 1 | 5 | 0.04421 dex |
| Survey, infrared | 0 | 7 | 0.04282 dex |

All raw accelerations point inward. Subtracting the acceleration at
the survey origin reverses 22 of 162 samples for the H I orientation
and 28 of 162 for the infrared orientation. No direction meets the
0.03 dex criterion after point subtraction in any geometry. The
opposing mean cancels any spatially uniform frame acceleration.
