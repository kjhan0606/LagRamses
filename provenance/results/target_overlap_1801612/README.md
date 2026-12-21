# Six candidate zoom regions in the 25 Mpc/h parent

Grammar job 1801612 compared the initial cell and particle IDs in the eight
exported traces from four photometric halo-mass selections. All refer to the
same z=0 collisionless parent. Each trace includes the HOP members and all
particles within three provisional virial radii of its catalogue centre.

The [staging list](targets.csv) includes groups 434, 451, 470, 487, 503 and
1059. They share no traced parent cell, even after padding each trace by one
parent cell along all three axes. The [pairwise distances](overlap.csv)
use periodic boundaries. This geometric check does not establish that the
eventual high-resolution regions will be free of coarse particles.

The search required all four photometric anchors, at least 500 equivalent
parent particles for each of five halo centre estimates, and disjoint
padded traces. Six combinations qualified. Among them the selected six
minimize the sum of the periodic bounding-box volume fractions, a proxy
for staging cost. Group 973 drops below 500 under recentering. Group 450
has a much larger bounding box. The DDO 47 anchor uses stellar M/L = 2
in the V band. These choices favour tractable regions and do not define
a representative population of galaxies.

Keep this parent separate from the 100 Mpc/h early-peak experiment. Use
each candidate's own traced coordinates when generating matched zoom ICs.
The stellar counterparts, radial force convergence and particle counts
must be measured in the evolved hydrodynamic runs. No QUMOND or BIMOND
galaxy identification enters the selection.
