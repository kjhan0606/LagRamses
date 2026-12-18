# Specific gravitational torque at z about 49

At each fixed Eulerian location we compute the gas-mass-weighted mean
of (r minus its centroid) cross acceleration. The units are km²/s².
This instantaneous contribution excludes pressure and mass flux.
The catalogues are the same as in 1776297. Their windows can overlap.

We use the periodic lattice heat kernel with variance s² per axis,
where s is one or two mesh cells. In one dimension the infinite
kernel is exp(-s²) I_n(s²), with I_n the modified Bessel function.
Its first moment n W_n equals s² (W_{n-1} - W_{n+1})/2. Thus a
centred difference of a smoothed field gives its first spatial moment
after scaling by s². Periodic images are included. A gradient force
at constant density has zero torque because the centred differences
commute. The test compares the Fourier result with direct weighted
sums, including a wrap around the box, and checks constant-density
and constant-acceleration limits.

The q and l vectors use each simulation's own evolved gas and force.
The qb and lb vectors use Newtonian gas gravity on that same gas.
At 8192 random positions with s=1, q versus qb and l versus lb give
median angles of 7.09 and 6.32 degrees. The q versus l angle is 90.57
degrees and the median ratio of magnitudes is 4.29e-5. At s=2 the
angle is 90.48 degrees and the ratio is 1.93e-4. The initial gas fields
and subsequent evolution differ. No galaxy rotation curve follows
from these high-redshift grid moments. Time and mesh convergence
remain to be checked.

Job 1776830 stopped when the density contrast failed the positive
mass check. Job 1776840 uses one plus the density contrast and
verifies positivity and unit mean before convolution. The prior
energy and site checks also ran. The two NPZ files contain vectors
for each location in the order of sites.npz followed by the pilot.
