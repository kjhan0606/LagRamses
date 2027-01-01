# Gas pressure and rotation in the G451 comparison

The [joint comparison](../../tools/g451_joint_rar.py) already measures
the offset between the gas streaming acceleration and the native inward
acceleration. The [momentum calculation](../../tools/g451_pressure.py)
now separates the terms in this offset along the same radial segments
in ΛCDM and QUMOND at both initial resolutions. It uses the saved
[stellar-frame gas measurements](../g451_momentum_registration_1917396/).
No extra integration or snapshot is required.

## Converting the gas measurements to dex

Let \(S=\langle v_\phi\rangle_\rho^2\) and \(F=R g_{\rm grav}\)
in the same squared-speed units. For each signed contribution \(A_i\)
to \(F-S\), we report
\[
d_i=-A_i\frac{\log_{10}(F/S)}{F-S}.
\]
At equality the coefficient is \(-1/(S\ln 10)\). The terms sum to
\(\log_{10}(g_{\rm rot}/g_{\rm grav})\). This logarithmic mean gives
an additive convention even when a term is negative. It does not
estimate the change in the galaxy if a physical process were switched off.

The native momentum balance uses density-weighted peculiar velocities.
We separate the difference between the median and density-weighted
inward forces. If all four profiles support the proper relative force,
we also include the homogeneous background contribution. We keep the
azimuthal velocity variance separate from thermal pressure. A decreasing
pressure profile gives a positive term in \(F-S\) and a negative term
in the logarithmic streaming offset.

We compare a thermal gradient and a radial flux derivative only if
all eight endpoints have three disjoint rings clear of the central
cell. Each vertical spacing must sample three distinct cells at every
azimuth without crossing the central cell. We report each common
spacing separately. A missing derivative stays in the remainder,
which also includes time dependence, frame effects and sampling
errors. A missing momentum record leaves the original RAR comparison
available. The pressure diagnostic does not determine eligibility.

For each term we interpolate in log baryonic acceleration using the
weights of each source mesh. The output includes both models, their
difference on the fine mesh and the range over independently varied
meshes. The code checks the sum on every track at both endpoints and
the midpoint. Extremes of different components need not occur on the
same tracks and should not be added.

## Tests and registration

The [85 tests](suite.txt) include the loss of one vertical sample
among 64 azimuths, a missing radial derivative, the equal-speed
limit and the recovery of the original residual. An additional
[reader test](reader.txt) used two synthetic HDF5 discs. It found
a negative pressure contribution with declining pressure and zero
with uniform pressure. The [staging test](staged.txt) exercised
26 checks using files from the pinned Git revision. These artificial
discs do not establish the magnitude of pressure support in G451.

Grammar accepted the [script](preflight.json) for the
[replacement observer](binding.json). The site assigned priority
one despite the initial hold option. We explicitly held the same
new job, verified its script and arguments, and released it before
retiring the old observer. The registration records are in
/gpfs/kjhan/RAR_QUMOND/analysis/g451_pressure_yTbgu7Fm. The existing integration, resolution and stellar-selection
jobs were left in place.

The [queue after the update](after.psv) preserves the eight upstream
jobs and their dependencies from the [original queue](before.psv).
The [accounting record](accounting.psv) shows zero runtime for the
retired observer 1919929. Its replacement 1920148 waits for 1919927.
