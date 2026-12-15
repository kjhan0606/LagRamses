# NGC 1744 gas registration

Grammar 1751472 completed on grammar007 in 3 s at revision
5c50e340811cc9a6f196c3ab52d4a3608aebf4fe. The [disc job](../../tools/ngc1744_disc.sbatch)
used the six MHONGOOSE intensity, mask, and beam maps and checked the
[public manifest](../ngc1744_public_inputs/inputs.sha256).
The input manifest also includes an S⁴G photometric profile.
No measured velocity field or spectral cube entered the calculation.

The deprojection uses 9.3 Mpc, inclination 62 degrees, and position angle
162 degrees. Each map reproduced the masked pixel counts and signed H I
mass in the 40 annuli from [Grammar 1737671](../ngc1744_hi_1737671/measured/annuli.csv).
The nonnegative maps preserve the signed total in each annulus. The
[angular moments](measured/angular_mass.json) track changes within each
ring. Both maps remain in the run directory for the gravity calculations.
The original manifest passed. Run `sha256sum -c --ignore-missing artifacts.sha256`
here to check the archived subset.
