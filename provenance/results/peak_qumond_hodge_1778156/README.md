# Transverse residual in the fixed-source QUMOND field

Grammar 1778156 solved Newtonian and QUMOND fields using the same gas
source from the early L14 zoom, restricted to a 256³ periodic grid. The
code constructs the simple-MOND flux on cell faces using the same
staggered gradient and transverse interpolation as the independent
[periodic reference solver](../../tools/peak_uniform_force.py). It solves
the second Poisson equation from the flux divergence. The QUMOND face
field minus the algebraic face flux is a discrete divergence-free
residual, including any constant harmonic contribution of the periodic
box. Both cell-centred fields reproduce the independent solver.

For the zoom source, the norm of the residual divergence divided by the
norm of the QUMOND source is 1.30e-12. The residual face-field norm is
0.1097 times the QUMOND face-field norm over the full box. Newtonian
and QUMOND Poisson residuals are 1.41e-12 and 1.31e-12. The norms of
the divergence and fields have different dimensions and are reported
with the denominators stated above.

Near the target, compare each field after subtracting its own aperture
mean. In the seven-cell and 33-cell samples, the face-flux residual
norm divided by the QUMOND fluctuation norm is 0.21233 and 0.21225.
The corresponding local cell-centred algebraic values are 0.21231 and
0.21224. The norm of the difference between those two algebraic field
definitions, normalized by the QUMOND fluctuation, is only 3.52e-5 in
both samples. The earlier [fixed-source comparison](../peak_fixed_algebraic_mesh_1778107/README.md)
uses common Fourier-mode filtering. The current 256³ solve uses the full
restricted grid, so exact equality between the two records is not expected.

A sinusoidal one-dimensional control gives a residual face-field norm
below 2.4e-15 of QUMOND. A nonseparable analytic source gives a nonzero
residual of 0.0549 and a relative residual divergence below 2e-14.
These controls and both Poisson residual checks passed. The decomposition
explains the finite-grid difference between QUMOND and the local algebraic
field for this source. The transverse contribution is a known property of
QUMOND, not a new law or a detection.

The calculation uses a periodic box, a particular interpolation function,
zero prescribed external field and one early baryon-only GR-seeded gas
state. It cannot establish convergence of the native adaptive-mesh force
or a galaxy-scale RAR prediction. The source restriction discards L14
structure. The native QUMOND and Newtonian runs also evolved separately,
so their [earlier vector comparison](../peak_algebraic_vector_1778017/README.md)
is not an identical-density test.
