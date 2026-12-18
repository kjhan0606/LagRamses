# Moving AMR boundaries across the H I distribution of DDO 52

Grammar 1775604 verified and reused the compiled fixed-field test
from [1775315](../ddo52_native_1775315/) on two registered gas maps.
The base block spans ±6 kpc in the plane and ±1 kpc vertically.
Along x or y we replaced the last refinement with its parents outside
±5 or ±3.5 kpc. The other axis remains unchanged. The 108 arcsec
ring crosses both boundaries. The 72 arcsec ring crosses only the
3.5 kpc boundary. The innermost ring lies inside both. We average
the original densities over each leaf and check the total mass.
The 64 kpc periodic cube has finest cell sizes of 250 and 125 pc.

We evaluated Newtonian and QUMOND forces for the two source maps.
Each ring uses the median inward acceleration from 4096 angles.
Centres averages the two closest planes on either side of the disc,
interpolates along the interface and then across the unequal column
spacings. Replicated extends each leaf value to virtual fine cells
before linear interpolation. Both reproduce the baseline speeds
and the archived halo differences when the boundary is at 6 kpc.

The contrast measures log acceleration at 72 arcsec relative to the
line in log radius between 36 and 108 arcsec. A gap is QUMOND minus
baryons plus the specified halo. A shift subtracts the gap for the
same map, halo and finest level in the original 6 kpc block. Stellar
and concentration columns are offsets in the halo prescriptions.
Profiles report fractional shifts in equivalent speed. Directional
changes in acceleration use the original ring median as denominator.
The outward column counts nonpositive inward samples.

This single-rank calculation uses fixed baryonic densities, prescribed
haloes and no external field. We read no observed velocities. The
input manifest refers to the Grammar directory. See the
[matched comparisons](../ddo52_edge_summary_1775607/).
