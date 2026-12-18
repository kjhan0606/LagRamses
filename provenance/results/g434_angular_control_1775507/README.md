# Matched gas angular momentum before halo collapse

Grammar jobs [1775506](../g434_angular_control_1775506/summary.json) and
[1775507](summary.json) used f5f0e0d3 and existing Group 434 outputs.
The Newtonian and QUMOND arms share the baryon-only initial gas fields,
background and 0.085 supercomoving step. Earlier comparisons verified
the matched leaf geometry at [step 24](../g434_local_gravity_1765503_1765504/README.md)
and [step 72](../g434_timestep_fields_1766367/README.md). At step 24
we also use [QUMOND with twice the step after step eight](../g434_timestep_fields_1765341/README.md).
At step 72 the third field is LCDM 1767665. It includes CDM and uses a
different transfer function and expansion history.

For each volume, we integrate the mass-weighted cross product of
displacement from the gas centroid and peculiar velocity relative
to its bulk. The table gives vector magnitudes in physical kpc km/s.
Every AMR leaf contributes at its own centre. The full mask contains
15,116 parent cells. The two smaller volumes consist of entire parent
cells whose centres lie within five or eleven parent spacings of
(128,125,127) in zero-based xyz order. This centre maximizes distance
from the mask exterior, with ties resolved by index order. These
staircase boundaries enclose 515 and 5,575 cells respectively.

| Redshift | Window | QUMOND | Newtonian baryons | Third field |
|---|---|---:|---:|---:|
| 94.52 | Mask | 0.0649914 | 0.00915854 | 0.0649937 |
| 94.52 | Five | 2.7725e−5 | 3.7412e−9 | 2.7728e−5 |
| 94.52 | Eleven | 1.4210e−4 | 7.9477e−9 | 1.4211e−4 |
| 85.87 | Mask | 0.233151 | 0.0105439 | 8.57883 |
| 85.87 | Five | 1.4948e−4 | 4.3829e−9 | 0.06719 |
| 85.87 | Eleven | 6.7236e−4 | 2.2444e−8 | 0.36600 |

At the earlier epoch the QUMOND time-step difference in the vector
is at most 0.013% of the QUMOND minus Newtonian vector difference
over these three volumes. This tests time integration at one epoch.
At the later epoch the full-mask magnitude ratio is 22.1. The earlier
[gradient decomposition](../g434_angular_1775469/README.md) shows
that shear dominates this irregular volume. The large ratios in the
smaller windows divide by nearly vanishing Newtonian moments. Neither
ratio measures centrifugal support. The volumes differ in size, shape
and gas content. Spatial cancellation requires separate radial tests.

In each JSON file Q denotes QUMOND and N denotes Newtonian baryons.
The third field is T for the longer step or L for LCDM. The comparison
uses the same mass and bulk checks as the earlier analysis and
reproduces the Q and L vectors at step 72. Run sha256sum -c artifacts.sha256
in each directory. Larger inputs remain in the matching Grammar directories.
