# Stellar companions of WALLABY J130235−113803

Grammar 1773713 used the [four group members](../rar_p2_dr2h_environment_1773434)
and the [optical disc geometry](../rar_p2_dr2h_profiles_1773173/geometry_summary.csv).
It read no resolved rotation speeds. We assigned all four companions a Ks
mass-to-light ratio of one in solar units and treated each as a point mass.

## Uniform external field in QUMOND

At equal distances the companions give a Newtonian field of 0.00286434 a0
at the centre. We projected that vector onto the optical major axis, the
inclined minor axis and their cross product. Photometry allows either tilt.
The field has a normal component of +0.685 or −0.681 times its magnitude.
We solved the periodic QUMOND equation with that uniform vector and without
it. We subtracted the mass-weighted acceleration of the source in each case.
The isolated 256³ calculation reproduced all twelve archived ring means
within a relative tolerance of 1e−9.

The table gives maximum absolute changes across six radii and both tilts.
The speed proxy is the square root of radius times the mean inward force.
It does not predict streaming in a non-axisymmetric potential.

| Stellar prior | Box width in beams | Mean radial acceleration | Speed proxy |
|---|---:|---:|---:|
| Constant SFR | 32 | 0.1243% | 0.0621% |
| Constant SFR | 48 | 0.1078% | 0.0539% |
| Formed mass | 32 | 0.1704% | 0.0852% |
| Formed mass | 48 | 0.0675% | 0.0337% |

The cell width stayed at 0.125 beam. Changing the box shifted the fractional
force response by up to 0.1214 percentage points for the formed-mass prior.
This exceeds the largest response in its larger box. The calculations do
not resolve the precise size of that effect.

## Differential Newtonian field

For a companion at separation s, the Jacobian of its acceleration has
operator norm 2 GM/s³. Integrating along a segment of length R from the
galaxy centre bounds the change by (GM/s²)[(1−R/s)⁻²−1]. For any companion
depth, s is at least D sin θ where D is the target distance and θ is the sky
separation. We used R = D tan α for ring angle α and the flux-based upper
bound on GM/s² for each companion. We summed the four bounds.

The result reaches 0.000327 a0 at the outer ring. Across these models and
radii the bound is at most 0.991% of the target's Newtonian baryonic radial
acceleration. This bound concerns the Newtonian input alone. The QUMOND
solve above omits spatial gradients of the external field. Neither estimate
includes group gas, other matter, or a satellite halo response.
