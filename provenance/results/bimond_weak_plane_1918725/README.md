# Native BIMOND response near equal sector densities

Grammar job 1918725 exercised the positive-coefficient FFTW
kernel on a fixed periodic cube. We supplied equal mean
ordinary and twin densities with opposite sinusoidal contrasts.
The Newtonian sum field vanishes and the difference field
satisfies the nonlinear modified Poisson equation.

For a plane wave on a periodic mesh the divergence is the
nearest-face flux difference. Integrating the density difference
fixes the face flux up to a constant. Half-period antisymmetry
fixes the constant. For each face flux \(F\), the exact difference
gradient is
\[
g=\tfrac12\,{\rm sgn}(F)\left[|F|+\sqrt{|F|(|F|+16a_0)}\right].
\]
The calculation inverts the flux recovered from the densities
passed to the native kernel. The input amplitude is the peak
absolute face flux divided by \(a_0\).

| Mesh | Weak-source exponent | Maximum relative force error | Maximum algebraic residual |
| ---: | ---: | ---: | ---: |
| 16³ | 0.5000488608 | 1.66e-10 | 8.50e-10 |
| 32³ | 0.5000488570 | 1.35e-10 | 8.73e-10 |

The exponent uses the two smallest nonzero flux amplitudes,
\(10^{-6}\) and \(10^{-8}\). The [plane-wave results](weak_plane.json)
cover \(10^{-8}\) through \(10^{-2}\) and an exactly uniform
input. The ordinary and twin gradients sum to zero in each
case. The weak difference response approaches
\({\rm sgn}(F)\sqrt{4a_0|F|}\). Its derivative with respect to
the source amplitude diverges at exact equality in the absence
of an imposed differential field. The [3D continuum control](continuum.json)
agrees with the range of errors in the
[earlier calculation](../bimond_continuum_1766081/).

## Matching about a nonzero static field

Let \(\boldsymbol g_e\) be a prescribed constant difference field
and \(y_e=|\boldsymbol g_e|/a_0\). The positive-coefficient flux
has the linear derivative
\[
D F_e = \mu_e\left(I+L_e\,\hat e\hat e^{\mathsf T}\right),
\qquad
\mu_e=\frac{y_e}{4+y_e},\qquad L_e=\frac{4}{4+y_e}.
\]
For a Fourier mode at angle \(\theta\) to \(\boldsymbol g_e\),
the difference potential is the Newtonian potential of the same
density difference multiplied by
\[
C_e(\theta)=\frac{1}{\mu_e(1+L_e\cos^2\theta)}.
\]
At \(y_e=1\) this multiplier is 2.77778 along the field and 5
across the field. The ordinary and twin potentials use half the
sum potential plus or minus half the difference potential,
respectively. This derivative is a conditional static matching
criterion. The native test uses zero imposed field, and a
relativistic background requires a separate derivation.

The [revisions](revisions.txt) identify the lagRamses kernel and
the lagCAMB weak-field interaction used in the continuum control.
The test completed in 13 seconds on two CPUs and wrote compact
diagnostics. The same [accounting record](accounting.psv) follows
lagCAMB job 1918158. We added the debug partition and set 4 GiB
per task using the measured memory of its predecessor. Job
1918158 keeps the same two wavenumbers, source revision, priority,
and length of integration.
