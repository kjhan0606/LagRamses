# Circular speed convergence in a thick Gaussian disc

Grammar 1775299 used the same imposed oblate Gaussian at three resolutions
in a 100 Mpc/h periodic cube at a = 1. The radial Gaussian dispersion is
one L17 cell (1.133 kpc), and the vertical dispersion is one quarter of
that. The mass of 9.27517 billion solar masses sets the scale from the
NGC 2403 pilot. The profile is synthetic and has no halo. The calculation
does not fit a rotation curve or predict formation in LCDM.

The single-rank solver used the isolated GMRES(200) runtime from 1775251.
Both solves reached relative residuals below 1e-9 in all three runs.
At L21 the Newtonian and QUMOND solves took 537 and 987 iterations out
of 1200. The finest mesh has 475672 leaves including 432640 at L21.
The field calculation uses the full QUMOND source and second Poisson
solve. We average the adjacent planes, interpolate the Cartesian gradients
to 128 equally spaced angles and compute speed from the mean inward
radial force. The last column of curves.tsv is azimuthal scatter in the
speed, not a measurement uncertainty.

For the isolated Newtonian comparison we integrate the oblate Gaussian
force over the auxiliary coordinate u from zero to one. The integrand
is u^2 exp[-(Ru/sigma)^2/2] / sqrt[1-(1-q^2)u^2], where q=0.25.
The prefactor is sqrt(2/pi) GM R/sigma^3. The spherical limit agrees
with the enclosed Gaussian mass formula. At L21 the largest absolute
fractional speed discrepancy is 0.1294% at 0.6 kpc.

QUMOND speeds change by 0.145 to 0.756% from L20 to L21. At the three
pilot radii (1.77, 2.18 and 2.57 kpc) the changes are 0.304%, 0.223%
and 0.145%. This is a resolution comparison, with no independent
QUMOND reference. The rings are inside the finest block. These tests
do not measure errors on an AMR boundary, the real galaxy's gas
structure, or radii below 0.6 kpc. The production default remains
GMRES(40).

Run `sha256sum -c artifacts.sha256` here. The two-plane data for
curves.py are in /gpfs/kjhan/RAR_QUMOND/analysis/peak_disc_force_1775299.
