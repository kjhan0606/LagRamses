# NGC 1744 centre sensitivity from infrared light alone

The [photometry runner](tools/ngc1744_stellar_photometry.sbatch) uses
the four pinned files in [the S4G manifest](results/ngc1744_public_inputs/photometry.sha256).
The two fixed positions are the P3 light centre and the adopted H I centre.
No rotation speeds or spectral cube enter the comparison.

In each 16 arcsec annulus use identical disc offsets at both centres.
Keep a pair of reflected positions only when all contributing pixels
are valid for both positions and both centres. The smallest singular
value of the pixel to sky matrix bounds the required pixel search
radius for a given disc radius. The deprojection stretches the minor
axis, so the sky radius cannot exceed the disc radius.

For centre j define M_j as the signed mean brightness after nominal sky
subtraction and D_j as the mean absolute difference of reflected samples.
A common uniform increase s in the subtracted sky changes the asymmetry
to D_j / [2 (M_j − s)]. Use the entire interval from minus to plus the
catalogue sky error. When both denominators stay positive the sign of
the difference follows the affine expression
D_1 M_2 − D_2 M_1 + (D_2 − D_1) s.

The centres.csv output records a strict ordering only if the difference
keeps a nonzero sign throughout the interval. An interior crossing gives
the sky shift at equality. Endpoint ties and numerically ambiguous cases
remain unresolved. Any nonpositive denominator makes the comparison
unsupported over the full interval. The two rows for an annulus repeat
the same decision and represent one comparison.

The comparison measures sensitivity to a common offset only. Spatial sky
gradients, foreground subtraction, intrinsic asymmetry and differences
in interpolation can affect the result. Lower asymmetry alone does not
identify the dynamical centre. Retain both centre choices for tests of
the predicted force before examining independent velocity data.
