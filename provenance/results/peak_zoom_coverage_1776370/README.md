# Multilevel snapshot control

Grammar 1776370 checked the particle birth masses against the initial
oct counts in Group 434 run 1767665. Each row of the count matrices
denotes a birth mass class. Columns denote the deepest AMR grid at
the current position. The calculation also deposits particle mass
onto the L8 mesh with periodic cloud-in-cell weights, including donors
outside each aperture. A boundary test checks full and half weights.

The test centre is the fixed L8 cell (128,128,128) in this control box.
At a = 0.011511148 the 33 and 257 cell apertures contain 144948 and
1108442 finest particle centres. Neither aperture receives coarse CDM
mass by either measure. These counts describe fixed volumes in another
simulation. They do not establish halo membership, the resolution of
l_PP, or convergence of a galaxy rotation curve.
