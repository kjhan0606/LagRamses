# Gravity near the two selected sites in the 100 h⁻¹ Mpc parent

[Grammar 1795066](sites.csv) compared three periodic calculations
at z = 48.98. Both nominated sites have gas accumulation in the
[earlier aperture study](../peak_reference_aperture_evolution_1790291/).
We use the same six sites and the original 8,192 random positions.
All statistics are descriptive. The positions overlap and sample
one realization. The two sites were selected after inspecting
gas compression and mass profiles.

## Fields and aperture measures

L is the Newtonian acceleration from ΛCDM gas and CDM. Lb and Lq are
the Newtonian and QUMOND accelerations from that gas alone. Q and N
are the accelerations from separately evolved baryon-only runs with
the same initial fields and expansion history. Qb evaluates Newtonian
gravity on the Q gas map. Q and N differ by the QUMOND switch.
L and Q use different transfer functions, matter contents and
expansion histories. The baryon-only seed uses GR with a Λ background.

The solver deposits CDM particles by cloud in cell. We solve for
the Newtonian and QUMOND potentials on the periodic 256³ mesh.
The two implementations for the ΛCDM gas agreed to relative norm
below 10⁻⁹. We verified the six published inner minus outer density
contrasts against [the original measurements](../peak_short_law_1794877/sites.csv)
for each model. No test galaxy velocities enter this calculation.

Each sphere contains 33 or 257 grid points. We subtract the vector
mean within the sphere, then concatenate all components for the
cosine and the ratio of norms. The radii are 0.78125 and 1.5625
comoving h⁻¹ Mpc. Neither sphere resolves a rotation curve.

For each field g and centred position x we fit the matrix D in
g ≈ Dx by unweighted least squares. The negative trace estimates
gravitational convergence in Myr⁻². A positive value describes the
acceleration gradient, not the sign of the gas velocity. For the
difference field we decompose the squared error into three mutually
orthogonal parts. The first comes from the isotropic term tr(D)I/3.
The second comes from the symmetric trace-free part of D. The rest
includes the antisymmetric linear part and all higher spatial orders.
We verify the power sum for each position and check the fit against
an analytic example with both compression and shear.

## Results after subtracting the mean vector

G is 1 − ‖Q − L‖² / ‖N − L‖². It measures the fractional reduction in
squared error relative to the matched Newtonian baryon calculation.
The column headed post uses the same snapshots but removes Fourier
modes with kL_box/(2π) < 4 from the final accelerations.

| Site | Radius in cells | cos(Lq,L) | cos(Q,L) | rms Q/L | G | cos(Q,L) post | G post |
|---|---:|---:|---:|---:|---:|---:|---:|
| l_PP | 2 | 0.990 | 0.387 | 3.89% | 2.73% | −0.581 | −1.27% |
| l_PP | 4 | 0.992 | 0.284 | 6.24% | 2.97% | −0.613 | −2.12% |
| q_PP | 2 | 0.980 | 0.651 | 7.79% | 9.33% | 0.709 | 5.04% |
| q_PP | 4 | 0.986 | 0.454 | 12.38% | 9.45% | 0.265 | 2.84% |

At radius two the isotropic term accounts for 72.6% of the squared
Q − L difference at l_PP and 44.5% at q_PP. At radius four these
fractions fall to 39.2% and 4.8%. At q_PP the trace-free term then
accounts for 50.7% and the remainder for 44.5%. Thus a difference
in the spherically averaged compression does not capture most of
the disagreement at the larger q_PP radius.

Among [8,192 comparison positions](stats.csv) the median G at radius
two is 0.99%. At the 2,206 positions with positive gravitational
convergence in both Q and L the median is 3.48%. This latter sample
conditions on the final fields. It is useful for describing selection
effects and cannot estimate success on unseen galaxies. After removing
long waves from the endpoint, the median over all positions is −0.20%.

Both candidates have a positive cosine here. The negative value in
[Group 434](../g434_align_1795033/) was measured in a different
volume, region and epoch. The contrast between sites supports keeping
both candidates in the zoom comparison. A cut on the final acceleration
field cannot measure nonlinear coupling during evolution. Grammar
1795084 will use the [filtered initial conditions](../../short_wave_parent_2026-12-20.md)
after the paired density and velocity comparison 1794887 succeeds.
