# Early gas motions on the common parent grid

Grammar 1776588 measured gas velocities in spherical sets of L8 cells at
a = 0.020007157295234. The radius is defined using cell centres. The
spacing is 11.58 physical kpc in the executable units. The six pilot sites
and three selections use the same coordinates for both snapshots.
The selections overlap and do not constitute independent galaxies.

After subtracting the mass-weighted bulk velocity, the script projects
peculiar velocities onto rigid rotation about the gas centroid and onto
isotropic motion proportional to the displacement from that centroid.
These projections are orthogonal. Positive inward speed denotes the RMS
amplitude of a contracting peculiar flow. The remaining energy includes
shear. The test does not establish net collapse against cosmic expansion.
The columns in each NPY file follow the names list in peak_gas_motion.py.

At l_PP within four cells, the internal RMS speeds are 19.29 km/s in
LCDM and 1.416 km/s in QUMOND. The inward amplitudes are 12.73 and
0.887 km/s. Rigid rotation accounts for 8.26e-5 and 1.94e-8 of the
internal kinetic energies. These are coarse, fixed Eulerian apertures.
Unresolved internal angular momentum may change the result. The ICs
and backgrounds differ. Neither number measures a disc rotation speed.
