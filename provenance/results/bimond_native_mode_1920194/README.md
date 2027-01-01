# Evolution of a linear BIMOND mode in the ordinary volume coordinates

The [Fortran module](../../../patch/lagRamses/bimond_shared.f90) takes
four initial scalar amplitudes per real Fourier mode. It evolves them
without reading a transition matrix or resetting them at later times.
The [lagCAMB equations and limitations](https://github.com/kjhan0606/lagCAMB/blob/8e56d4aeeb3d81ea3cdcc10e115ed8f3f8c1f23e/fortran/tests/bimond_validation_2026-11-07/shared_dust.md)
apply. Both metrics share a flat background with equal densities of
pressureless matter and a common vacuum term. The calculation assumes
the bare interaction and equal positive Einstein–Hilbert coefficients.

## Variables and forces

Write \(B\) for comoving box length in units with \(c=1\). A signed
integer vector \(\mathbf n\) fixes \(k=2\pi|\mathbf n|/B\). A cosine
describes the lapse and counts. A longitudinal sine describes motion.
The input state contains the mean lapse \(\Psi\), mean momentum \(U\),
ordinary minus twin count contrast \(D\) and momentum difference \(W\).
Use \(\rho=8\pi G\bar\rho_{\rm sector}\) and pass \(\rho a^3\) as mass.
The integrator uses \(\ln a\). Dots below denote cosmic time derivatives.

For \(s=4\Lambda/\rho-1\), define \(X=-6/(s^2-3)\),
\(f=2s/(s^2-3)\) and \(m=(2\Lambda-\rho)/(2\Lambda+\rho)\).
The equations give \(\dot D=-kmW/a^2\) and \(\dot W=kfD\).
An ordinary clock and spatial volume introduce the same count shift
\(C/2=(3HW/k-XD)/2\) in both sectors relative to the mean comoving
density contrast. Thus the mean displacement in the unit box is
\([2k\Psi/(\rho a^2)-C/(2k)]/B\) and the difference is \(-D/(kB)\).

Each derivative in code time contributes \(a^2 d/dt\). With
\(\dot U=k\Psi\) the mean acceleration and its sector difference are

\[
\bar g=\frac{a^2}{B}\left[k\Psi-\frac{a^2}{2k}
(\ddot C+2H\dot C)\right],\qquad
g_o-g_t=\frac{a^2}{B}(\dot m W+mkfD).
\]

At \(m=0\) both sectors have the same velocity. Their accelerations
can still differ. Carrying \(W\) through this point avoids division by
\(m\). The constraints have a separate pole at \(s=\sqrt{3}\).
The code rejects intervals touching or crossing that pole. Solutions
on the far side use independent local data. No matching across the
pole is implied.

The three output rows for each sector give displacement, drift and
acceleration in the order used by
[bimond_chart_fields_at](../../../patch/lagRamses/bimond_chart_fields.f90).
A zero-length time interval only projects the input state. Status 1
denotes invalid inputs, 2 a pole, 3 a numerical failure and 4 a step
that is too large for the interval estimate. Failed calls leave both
output arrays unchanged. The step check cannot establish convergence.

## Validation on Grammar

The five [interface tests](../../../tests/bimond/test_shared_native.py)
passed with GNU Fortran 13 and runtime bounds checks. They cover the
common solution, the sign of the relative force, zero mobility, input
rejection and the face convention. The
[comparison](../../../tests/bimond/verify_shared_native.py) uses four
basis vectors at 64, 128, 256 and 512 steps. It compares RK4 in log
scale factor with DOP853 in scale factor, differentiates the lagCAMB
drift along the solution, and checks volume and face averages on a
periodic mesh. Each error divides the largest absolute difference by
the largest absolute reference in that group. The split test carries
the native state through two successive calls. The G451 scale example
uses only the box length and mass normalization with zero vacuum term.
None of these infinitesimal basis vectors prescribes primordial power.

Grammar accepted [job 1920194](../../../tests/bimond/shared_native.sbatch)
at 22:04:45 KST on 1 January 2027. It was pending on successful
completion of 1920051. The stored script matched SHA-256
`f7c2edd38bbcbd62e6b3b76b7b7a3f1cbb0f0bcf8f2fef606245c8db9dfbfd9f`.
It pins lagRamses `c4ce579d2ba424dcad54bcd97751e1762f85625c`
and lagCAMB `8e56d4aeeb3d81ea3cdcc10e115ed8f3f8c1f23e`.
The job requests one CPU, 2 GiB and five minutes. It writes no
simulation snapshots or backups. The field equations and numerical
convergence await those jobs. The module runs separately from the
production AMR and gas solvers. It cannot supply a nonlinear force
law or justify adding BIMOND to the G451 zoom yet.
