# Gas motion in the G451 QUMOND zoom at redshift 29

[Grammar job 1924009](../registration.txt) read the [verified output](../../g451_z29_q_1913546/)
from step 959. At each of three density peaks we measured the gas about
the peak and about its earlier comoving position. The two positions for
the intersection of the five masks coincide. The six selections therefore
give five distinct centres. A change of peak position does not trace a
gas element.

The [profiles](kinematics.json) sample six radii between 0.25 and 8 proper
kpc at 64 azimuths each. We excluded rings that cross the central cell
or have a radius below twice the largest cell width along the ring.
On all [19 resolved rings](resolved.csv) the magnitude of the mean
azimuthal velocity was below 2 per cent of the azimuthal dispersion.
The mean peculiar radial velocity was positive on every such ring.
Thus the addition of Hubble expansion to the radial velocities cannot
account for the absence of a rotation signal.

At 8 proper kpc about the new tracer peak the mean azimuthal velocity
was 0.00142 km/s. The mean radial velocity was 0.402 km/s in peculiar
coordinates and 20.070 km/s in proper coordinates. After subtracting
the acceleration at each centre, the inward component of the simulated
field was nonpositive at every sampled azimuth on the 19 rings. The
samples need not be independent. These data provide no circular speed
for a galaxy RAR. They do not imply a measured circular speed of zero.

The star formation routine uses a fixed hydrogen abundance. With that
conversion the peak density in the 31,310,899 tagged cells reached
0.982 times the mean and 0.00491 times the density threshold. The
finest tagged cells were 301 pc across at level 12. The prescription
requires level 20, or 1.18 pc. No tagged cell met both criteria. The
volume contained no stars or black holes. A comparison of the two
gravity models at this epoch still requires the matching ΛCDM output.

Run `sha256sum --strict -c bundle.sha256` here and then use Python 3.10
or later to run `python3 -IsB verify.py | cmp - resolved.csv`. The check
reproduces the proper velocity moments and radial cuts from the saved
measurements. The original input and parent manifests refer to Grammar.
