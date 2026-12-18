# Fixed-source QUMOND and the local algebraic field

Grammar 1778107 restricted the QUMOND zoom gas snapshot at
scale factor 0.0100759619 to a 256³ periodic source. The Newtonian
and QUMOND Poisson equations used the same density field at each mesh.
The experiment then evaluated the local algebraic approximation using
the Newtonian field and compared it with the QUMOND solution.

The [solver-lattice method](../peak_mesh_response_1777722/README.md)
omits Nyquist planes and preserves the same Fourier input modes on
256³, 384³ and 512³ meshes. All output fields are filtered to common
256³ modes and sampled at the same physical positions. The spherical
samples contain seven or 33 L8 cells around the initial target. The
initial restriction discards finer zoom structure and the output filter
can discard high harmonics of the nonlinear field.

| Solver mesh | Sample | Absolute vector difference / QUMOND | Difference after each field mean is removed |
| --- | ---: | ---: | ---: |
| 256³ | 7 cells | 0.04415 | 0.21231 |
| 384³ | 7 cells | 0.04416 | 0.21234 |
| 512³ | 7 cells | 0.04417 | 0.21235 |
| 256³ | 33 cells | 0.04426 | 0.21224 |
| 384³ | 33 cells | 0.04427 | 0.21226 |
| 512³ | 33 cells | 0.04428 | 0.21227 |

The QUMOND and Newtonian force fields in this test use identical density,
so evolution of two different gas states does not cause the difference.
The result demonstrates a mismatch for this filtered periodic field and
local algebraic recipe. It does not isolate numerical error from the
nonlocal field contribution, or prove convergence of the AMR solution.
The native L14 comparison samples a different region and scale. Its
similar percentage is not itself a pointwise cross-validation.

The first job, 1778092, stopped because its cosmological metadata check
used a relative tolerance below the precision of the stored scalar. The
rerun checks the scale factor separately and applies the established
2e-6 tolerance to serialized cosmological parameters. Both Poisson
residuals are below 6e-12 in all three solves. The fields describe one
initial-condition region, not a galaxy or an observed RAR.
