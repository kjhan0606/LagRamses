# Composite-grid Schrödinger kinetic operator with a single shared face flux

Grammar 1766232 tested free waves on a fixed periodic 3D
two-level mesh. It advanced coarse and fine leaves jointly
with one Crank–Nicolson solve per step. No gas, dynamical
gravity or RAMSES snapshots enter the calculation. The
gravitational diagnostic applies the same periodic Poisson
operator to the predicted and analytic deposited densities
on a common 64³ analysis mesh.

For each face segment the jump matrix B acts on the
wavefunction. On a nonconforming face the two-point control
uses the adjacent coarse cell center directly. The
transverse scheme interpolates coarse values to the fine
cell's transverse position and applies the adjoint
distribution to the coarse cells. The volume-scaled
Hamiltonian is 0.5 M^(-1/2) B^T W B M^(-1/2). Here M is
leaf volume and W is face area divided by normal distance.
Both operators are Hermitian and annihilate the constant
state. Each coarse face in the interpolated operator
recovers its coarse selector when summing the four
subface interpolation rows. In regions away from periodic
seams the interpolated operator annihilates Cartesian
affine fields to 1.6e-12 at the finest resolution.

| Coarse side | Two-point fine-interface force-change error | Transverse fine-interface force-change error | Two-point packet gain error | Transverse packet gain error |
| --- | ---: | ---: | ---: | ---: |
| 8 cells | 6.44% | 5.96% | −8.22% | −8.24% |
| 16 cells | 1.71% | 1.69% | −2.20% | −2.89% |
| 32 cells | 0.417% | 0.385% | −0.53% | −0.92% |

The force-change error divides the difference between
numerical and analytic force changes by the analytic
final acceleration RMS in that region. Packet gain errors
are relative to the analytic change in patch mass sampled
on the common grid. At base 32 the fine-interface density
error for a single oblique plane wave is 2.06% with
two-point coupling and 0.696% with transverse coupling.
The timestep comparison changes the transverse
fine-interface force by 0.00796% of the reference
final RMS. The uniform spectral control differs from the
analytic final force there by 0.00198%.

For the finest interpolated packet run the maximum
relative mass drift was 2.91e-14 and the largest difference
between the direct midpoint face current and the measured
patch mass change in any step was 3.53e-16 code mass units.
Thus the transverse variant reduces the measured force
and plane density errors on the fine side, while the
two-point variant predicts the net packet gain more
accurately in this fixture. Astra 6.3 reviewed the
design and emphasized the affine and midpoint flux checks.

An initial batch 1766226 exposed an inconsistent unit
box wavenumber in the uniform spectral comparison. The
published batch uses the corrected control and verifies
its analytic patch gain. Job 1766232 finished with exit 0
and its artifact checksums passed. It produced no simulation
snapshots. This is a standalone kinetic feasibility test.
The operator has not been integrated into the native
lagRamses FDM step or tested with time-dependent gravity.
[Full metrics](kinetic.json).
