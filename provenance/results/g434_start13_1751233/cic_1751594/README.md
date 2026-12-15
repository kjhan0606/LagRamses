# Initial interpolation footprint of the Group 434 trace

Grammar 1751594 completed in 19 seconds with the seven inputs from
1751560. All 8,994,816 displaced children have all eight cell centres
of their cloud-in-cell stencil inside the raw L12 mask. The minimum
clearance beyond the stencil is two complete layers. For 80 children
the clearance is less than four layers. The mask therefore covers
the initial stencil even at the least buffered point.

For each axis the lower index is floor(x − 0.5) in cell coordinates.
The test includes the upper neighbour even at zero weight, following
the eight-grid check in pm/move_fine.f90. Distances use the maximum
absolute coordinate difference. A hole or the end of the rectangular
patch counts as an unmarked cell. Histogram entry zero counts
incomplete stencils, entry one counts zero extra layers, and so on.

The numerical margin applies to the raw MUSIC map at z = 99.
The solver can refine or remove cells as particles move. Neither
a later coarse interpolation nor contamination by low-resolution
particles can be excluded with this test.
