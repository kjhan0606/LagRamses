# Gas contraction at density maxima near redshift nine

## Selection and interpretation

We set the following exploratory criteria after examining the original
pilot positions and the maximum density in QUMOND. We have not selected
the sites on the basis of their velocities. This exercise cannot provide
an independent test of the RAR. It asks whether the two existing centres
miss regions with coherent, three-dimensional contraction at the coarse
resolution of the parent. Keep both original zooms and the six pilot
measurements separate from this search.

Average the gas density inside a sphere of radius two cells (33 cells).
Identify all local maxima of this mean above the global mean in a
periodic 9 × 9 × 9 window. Give the earlier lexicographic index precedence
for exact ties. This choice prevents the inner samples from sharing
cells. The outer spheres can overlap. The single densest cell is a
separate diagnostic. Use the same rule in each calculation. Evaluate
each list at the exact same comoving coordinates in both models and at
both time steps. A correspondence in position need not mean that the
same material occupies the two apertures.

Measure [C](peak_gas_expansion_2026-12-21.md) inside two and four
cells (0.78125 and 1.5625 comoving Mpc/h). A value above one means
that the instantaneous rms radius of the selected gas is decreasing.
Check the formula against a sum over pairs. The more restrictive
criteria use the following tests at the same scale factor in every calculation.

1. Require the smaller sphere to be overdense and denser than the
   larger one. The second condition is equivalent to exceeding the
   mean density of the disjoint shell.
2. Require C > 1 in both spheres. At each radius repeat the calculation
   after removing the most massive cell and separately after shifting
   the centre by one cell in each of six directions. The stable sample
   must satisfy C > 1 in all of these measurements.
3. At each original centre fit peculiar velocity as a linear function of
   physical position with a free intercept and cell masses as weights.
   Add the Hubble flow. Divide the symmetric part of the resulting
   velocity gradient by H(a). Require all three eigenvalues to be
   negative at both radii. This is a test of a fitted flow on these
   scales. It cannot establish virial equilibrium or galaxy formation.

The [analysis](tools/peak_z9_peaks.py) stores zero-based Cartesian cell
indices and tables with axes (radius, position, measurement). Each row
contains the mean density divided by the cosmic mean, C, the three
ordered principal rates in units of H, C without the most massive cell,
the smallest C across six displacements and the largest fraction
of the mass in a single cell. The catalogue order follows decreasing
inner density. The additional selections are exploratory and do not
replace the fixed centres.
