# Does the gas angular momentum respond to the longest waves during early evolution?

We compare six lagRamses hydrodynamic runs in one 100 comoving Mpc/h
periodic volume, from z = 99 to a = 0.0200071573 (z ≈ 48.98). Each
model has two inputs. One includes the full spectrum and the other
[removes 250 long modes](../peak_short_ic_1794801/fields.json) with
0 < |n| < 4 from both the density and velocity perturbations.
The ΛCDM cut includes the associated CDM displacements and velocities.
The runs share the remaining phases. Each pair uses the same executable
and namelist. The Newtonian gas control N starts from the same
baryon-only input as Q and uses the same expansion history.
Only the gravity switch differs between Q and N in each pair.

The table gives the ratio of the rms gas specific angular momentum
with the long waves removed to its rms with the full spectrum. The
last two columns give the median angle between the full and cut
vectors in degrees at the final epoch.

| Shape | Q at z = 99 | Q final | N final | ΛCDM final | Q−N final | Q angle | ΛCDM angle |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 434 | 0.099 | 1.513 | 0.098 | 0.964 | 1.632 | 85.4 | 13.7 |
| 451 | 0.077 | 1.179 | 0.077 | 0.960 | 1.274 | 87.3 | 14.7 |
| 470 | 0.096 | 1.451 | 0.096 | 0.956 | 1.566 | 84.8 | 13.0 |

The QUMOND input loses most of the measured angular momentum when we
remove the long waves. At the final time the rms is higher in the cut
QUMOND runs for each shape. Doubling all dimensions gives ratios
of 1.409, 1.111 and 1.335 for Q, and 1.520, 1.201 and 1.442 for Q−N.
The Newtonian gas control exhibits similarly large direction changes
but its amplitude ratio stays below 0.10. This separates part of the
response of QUMOND from the sensitivity of its input. It does not
identify the mechanism. The aperture admits gas transport as well as
torques. Absolute magnitudes are still smaller in Q than in ΛCDM.
For example, in the original 434 window the full and cut Q values
are 4.94 and 7.48 proper kpc km/s, versus 55.62 and 53.60 in ΛCDM.

## Measuring volumes and comparison

The measurements use 8192 pre-existing random positions in the
[periodic parent catalogue](../peak_zoom_sites_1774962/). We centre
three irregular volumes on each point. Their shapes and orientations
come from the coordinates of the traced 25 comoving Mpc/h parent cells
for Groups 434, 451 and 470. Each cell contributes equal volume at its
centre. We repeat the measurements after doubling all three dimensions.
These are fixed comoving windows. Gas can enter and leave them. The
control has its own phases and normalization, and the locations do not
identify the three haloes. The 8192 positions share the same long waves.

We interpolate the density and the three components of momentum density
from the periodic 256³ grid. From the integrated moments we compute the
specific angular momentum about the gas centre of mass, with the bulk
velocity removed. The position conversion uses the scale factor of
each measurement. Velocities are peculiar km/s. The code checks the
HDF5 cell indexing, gas mass, site contrasts, zero signal for uniform
flow and the first moments of a linear velocity field. Q and N have
identical measured initial vectors. The spatial sampling of the controls
is 0.390625 comoving Mpc/h. The two window sizes test sensitivity to
the aperture, not numerical convergence of galaxy spins.

[The table of measurements](evolution.csv) includes the initial and
final vectors in aggregate and their changes over the interval. The
correlation is the sum of dot products divided by the product of the
two vector norms over all positions. Each median angle compares the
two vectors at the same position. The Q−N rows use the vector
difference at each site before computing the norms. Since Q and N
start from the same gas state, their final difference equals the
difference in their increments.

Grammar 1805341 used revision 6b85e7038. The site vectors remain at
`/gpfs/kjhan/RAR_QUMOND/analysis/zoom_spin_evolved_1805341/sites.npz`.
The manifest checks them there. The remaining files in the manifest
can be verified locally with `sha256sum --strict --ignore-missing -c artifacts.sha256`.
The inputs and the six simulations come from the
[earlier field comparison](../peak_short_law_1794887/). The [25 cMpc/h
test](../zoom_spin_pairs_1805331/) uses a different realization and
adds extra long waves to gas locally at z = 99. Neither experiment
measures the RAR of a formed galaxy.

[Trimming and spatial tests](../zoom_spin_regions_1805353/) quantify how the largest sites affect the rms ratios.
