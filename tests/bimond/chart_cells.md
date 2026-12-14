# Finite-volume check of coupled scalar modes

The compiled chart kernel advances two displacements, two coordinate
drifts and eight auxiliary amplitudes. For a signed integer wave vector
m let K = 2 pi |m|. A longitudinal displacement with amplitude d has a
sine phase and produces a cosine number contrast with amplitude -K d.
Use the same ordinary coordinate volume in both matter sectors.

The cell response averages the cosine over the three cell dimensions.
Each upper face averages the longitudinal sine only over the transverse
dimensions. Periodic differencing of opposing faces recovers the exact
cell average of the divergence for a resolved plane wave. Component
indices follow x,y,z and stored grid indices follow z,y,x. All fields
are linear perturbations. No background density enters the contrast.

The tests compare restriction from 16 to 8 cells per dimension for
cell values and for transverse averages of the four matching subfaces.
A compiled two-step fixture then combines all 12 basis columns in an
oblique mode. At each destination compare the reconstructed count to
the producer count, the rate to -k a^2 dz/dtau, and the divergence of
the acceleration to k a^4 times the common-chart acceleration amplitude.
The physical dimensionless wavenumber k obeys k box_z = K. Every
comparison includes the cell window. No sampled endpoint resets a
propagated state.

Run the software checks in tests/bimond with
`python -B -m unittest test_chart_cells test_compiled_chart test_chart_replay`.
The synthetic test uses precomputed linear transition matrices. It
does not supply primordial perturbations, validate a gravity closure,
or update particles or hydrodynamic cells in a live RAMSES calculation.

The native Fortran routine bimond_chart_fields_at sums supplied
longitudinal modes with independent phases at a batch of zero-based
xyz cell indices. The input amplitudes are displacement, drift and
acceleration per sector in the shared unit box. Each output contains
the count contrast followed by the upper xyz faces for displacement,
drift and acceleration. Invalid modes leave the destination unchanged.
The caller must supply each physical wave once with consistent phase
and normalization. The direct sum is intended for small mode sets.

chart_field_replay.py exercises each basis column separately with the
compiled update and compares the resulting fields to chart_cells.py.
Each reported component error uses the maximum absolute difference
over cells divided by the larger of unity and the maximum absolute
reference value. Keep the separate chart propagation error. Agreement
in projection alone cannot establish the accuracy of the time evolution.
Run test_chart_fields_native for a two-mode test with nonzero phases,
Fourier recovery of face amplitudes and cell restriction.

For each saved lagCAMB epoch the replay also projects the native count,
negative drift divergence and acceleration divergence onto the cell-averaged
cosine. In code time the reference coefficients are count, -k a² dz/dtau
and k a⁴ times the mesh acceleration. Each signed residual is measured
minus reference. The ordinary-minus-twin row subtracts the sectors before
taking norms. This checks signs even when their separate norms agree.

The relative error divides the infinity norm over twelve basis columns by
the reference row infinity norm. Rows at or below 64 machine epsilons times
the largest sector coefficient are unresolved. A missing branch also
prevents a match. A relative error above 1e-9 is a mismatch and takes
precedence over unresolved rows. This tolerance checks numerical transport
only. The stored endpoints never reset the propagated state, and matching
these rows does not select primordial modes or establish stability.
