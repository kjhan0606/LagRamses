# Uniform-grid check of the QUMOND direction at z near 9

Use the completed QUMOND parent 1795165. Repeat the
[previous measurement](peak_z9_contraction_2026-12-21.md) on the
unmodified source and verify the saved vector field. The two sites of
interest are ranks 2 and 4, which passed the shifted-centre tests.
Report all 56 positions. Use the earlier radius-two and radius-four
apertures and the original gas masses as weights in every comparison.

Represent each parent cell mass by a periodic Gaussian of standard
deviation 1.5 and 2.5 parent spacings. Sample this same positive
density on 256 and 512 nodes per side with coincident parent centres.
Check total mass and density at the common nodes. Use two solvers.

* Use the finite-volume discretization from the original comparison.
* Independently solve for Newtonian acceleration in Fourier space
  and project the algebraically scaled Newtonian vector field onto
  longitudinal modes, with no uniform field. Check the normalization
  and direction in a plane wave and the projector on a solenoidal test.

Assess changes in the transverse residual after centring the forces,
the one-factor residual, and the ratio of inward accelerations. Also
apply the algebraic factor to the full Newtonian field before removing
the mean to test the order of operations. Report the difference
between solvers and resolutions for each source separately. Treat
smoothing as a physical change of source, not a resolution change.
This is a fixed-density test with no new hydrodynamic evolution or
refined initial modes. It cannot test the AMR interfaces.
