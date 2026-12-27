# How the centre changes the inferred gas motion in G451

The [registered cells](../g451_region_history_1860287/) and the wider
tracer mask select different QUMOND density maxima at all three
epochs. We measured the gas velocity again in both simulations.
Each set of rings uses the local bulk velocity and the angular
momentum of the gas within 2 proper kpc of the chosen centre.
We sampled 64 azimuths at each of 0.25, 0.5, 1, 2, 4 and 8 proper
kpc. We use peculiar velocities and weight by gas density.

We considered four centres per simulation and epoch. The first
three maximize hydrogen number density within the tracer mask,
the 2,015 initial cells and the subset of 175 cells, respectively.
The fourth uses the coordinates of the peak in the other simulation
within the 2,015 cells. The first three centres coincide in ΛCDM.
In QUMOND all four centres differ. The two simulations therefore
give six distinct profiles per epoch and 18 across three epochs.

At every one of the 108 sampled radii the magnitude of the mean
azimuthal velocity falls below both the rms radial velocity and
the azimuthal velocity dispersion. The smallest number of distinct
leaf cells on a ring is 12. No sampled point lies in the central
cell. The rings do not establish a resolved rotating disc. Regions
below the mesh resolution and radii outside the sample remain untested.

At the coordinates of the ΛCDM peak, the mean radial peculiar
velocity is negative in ΛCDM and positive in QUMOND at all sampled
radii and epochs. The two planes depend on the local gas spin.
At the coordinates of the QUMOND peak inside the traced region,
the ΛCDM radial velocities vary in sign. No comparison identifies
the same bound structure or measures the physical expansion rate.

Grammar 1860326 reproduced the original [tagged profiles](../g451_followup_rings_1858863/)
before checking the alternative centres. The [profiles](centre_rings.json)
record each centre, bulk velocity, angular momentum and ring
measurement. The selection map points to a single entry for
coincident centres. The checksum lists refer to the analysis
directory <code>/gpfs/kjhan/RAR_QUMOND/analysis/g451_centre_rings_1860326</code>.
The [revision](revision.txt) identifies the [reader](../../tools/g451_centre_rings.py).
The job created no snapshots or backups.
