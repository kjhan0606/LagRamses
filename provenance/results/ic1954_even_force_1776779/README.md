# IC 1954 with radial and bisymmetric gas motions

On each ring, take independent radial and tangential velocity components
with harmonics 0 and 2. Dividing the line-of-sight velocity by sin(i)
cos(theta) gives f(theta) + tan(theta) h(theta) for two such series.
The sampled functions span four dimensions. Linear perturbations of a
circular squared speed occupy the same space. Products of these functions
span seven of the nine angular dimensions. Projecting them all out removes
every squared speed in this velocity family, including any gravitational
signal expressed through those motions. This conservative test cannot
assign a gas velocity to a force map.

Job 1776779 fits a unit linear contrast on projected force maps. The
minimum QUMOND score minus maximum Newtonian score bounds separation
from below. A feasible pair of convex combinations bounds it from above.
All margins use 1e-12 m/s² and refer to a weighted combination of rays.
A centred spherical halo only changes the removed ring means.

Using 256³ nominal and 512³ variable CO maps together, removing the
linear response gives gaps of 0.169 and 0.326 for three and five rings.
Removing all products gives upper bounds of 5.69e-9 and 1.04e-7.
Zero weight arrays denote no certified direction. On the 512³ molecular
grid alone, refitting gives 0.061 and 0.202 after removing products.
The coarse grid matters. These bounds apply to the sampled model sets
and linear contrasts, without using observed velocities.

Job 1776777 failed the orthogonality check after normalization near
coincident hulls. Revision 4681eaf3 projects the candidate again and
checks its gap directly. The accepted job kept the original tolerances.
