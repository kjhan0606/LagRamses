# Two-sector acceleration on a frozen BIMOND background

We test the conversion from two mass fields to accelerations at the
faces of a periodic grid. The test uses the same unequal metric scales
and rates as the [lagCAMB static response](https://github.com/kjhan0606/lagCAMB/tree/18836f6a3b4b973606e04c5df229b0aa53bfc5f0/fortran/tests/bimond_validation_2026-11-07/static_response_1782042).
Both calculations use the highest spatial derivatives in the linearized
equations on a single time slice. The source vector \(\mu\) contains
perturbations of ordinary and twin coordinate mass per coordinate volume
in the action units. The test supplies the sources independently.

## Two routes to a face acceleration

Let \(M\mu=k^2(\phi,\hat\phi)^{\mathsf T}\) in the common spatial
coordinates. The [lagCAMB plane solver](https://github.com/kjhan0606/lagCAMB/blob/18836f6a3b4b973606e04c5df229b0aa53bfc5f0/camb/bimond_plane.py)
calculates \(M\) by differentiating the local flux. In a comoving box
of side \(B\) use \(\xi=x/B\) and the ordinary clock \(d\tau=dt/a^2\).
The acceleration term in the equation for \(\xi\) has divergence

\[
 D\mu=a^4{\rm diag}(a^{-2},X^2/b^2)\,M\mu .
\]

The background has \(a=1,\ b=1/\sqrt{2},\ X=\sqrt{2}\).
The twin coordinate acceleration carries a factor of four relative to
the twin lapse gradient. A common source wave has opposite signs of
acceleration in the two sectors according to the archived response.
The equal-source cancellation of the [rational kernel](../bimond_weak_plane_1918725/)
applies to a different background and force law.

The [mesh calculation](../../../tests/bimond/static_mesh.py) uses
\(K=2\pi j\), \(w_i={\rm sinc}(j_i/N)\) with the normalized sinc,
and cell averages \(\bar\mu\). The average over the upper face
perpendicular to axis \(i\) has Fourier coefficient

\[
 \bar g_i=-i\,\frac{K_i e^{iK_i/(2N)}}{w_i |K|^2}\,D\bar\mu .
\]

The factor \(1/w_i\) removes averaging along the face normal.
A second calculation uses nearest-neighbour differences for the
gradient and Laplacian. The numerator then uses \(K_i w_i\)
in place of \(K_i/w_i\), and the denominator uses
\(\sum_j(K_j w_j)^2\). Both representations must reproduce the
cell divergence. An oblique wave can satisfy the divergence test
even when the face accelerations differ.

The [Fortran reference](../../../patch/lagRamses/bimond_chart_fields.f90)
directly projects the archived sine amplitudes of coordinate
acceleration with the conversion \(a^4/B\). Its count slot serves
only to integrate the mass cosine over the cell. The box has
\(B=2\pi/100\) in the producer units. Five independent waves sample
\(k=100\) and \(1000\), including an axial common source and oblique
ordinary, twin, common and opposite sources. The same phases and
amplitudes apply at all three resolutions. Fields exist only in memory.

## Scope and registration

[Grammar job 1919666](registration.json) runs the comparison at
\(32^3,64^3,128^3\). The [batch script](../../../tests/bimond/static_mesh.sbatch)
checks divergence and the spectral force separately in each sector.
It also measures convergence of the nearest-neighbour forces.
The [preflight](preflight.json) checks resource requests. The stored
script matched the pinned Git revision. The job was pending at registration.

The comparison tests the weak static response on one prescribed
background. It does not evolve the metric or either fluid, provide
primordial density and velocity transfer functions, or identify a
stable cosmological branch. No G451 input or production solver changed.
