# Identifying stellar associations independently in each gravity model

Grammar job 1804609 ran the [stellar group finder](../../tools/zoom_stellar_groups.py) on
two existing native outputs of the 100 comoving Mpc/h control. Both were saved at
a = 0.01169988 (z = 84.47). The ΛCDM file contains 49,970,817 particle records.
Neither snapshot contains a star particle. Both catalogues are empty. The job
verified the HDF5 checksums from the parent runs and wrote no simulation dump.
The control is separate from the six selected 25 comoving Mpc/h zooms.

The finder uses single-linkage friends-of-friends in periodic three-dimensional
space. Only stellar particles with positive current mass enter. A chain of stars
can join two concentrations. For each association above the chosen count threshold
the catalogue gives the number of stars, current stellar mass, mass-weighted
centre, and proper 3D radius enclosing half the stellar mass. The centre and radius
are left undefined if the association cannot be localized within half a box along
every axis using the reference star. The minimum stellar particle ID labels an
association within a snapshot and provides no correspondence across models.

The [checks](tests.log) include two synthetic groups with a periodic boundary
crossing and an isolated star, a comparison to exhaustive pair distances at
three linking lengths, and a native-layout fixture with CDM, stars and a sink
proxy. The fixture tests the use of current stellar mass and exclusion of zero
mass. The control settings of 1 proper kpc and two stellar particles exercise
the reader. They supply no galaxy resolution criterion. A spatial group alone
does not establish a bound galaxy, a rotating disc or a cross-model counterpart.

For an evolved snapshot run the script with SNAPSHOT --link-kpc L --min-stars N.
Set physical selection parameters independently of the model comparison. Check
how groups split or merge with the linking length, inspect stellar and cold-gas
kinematics and contamination, and establish correspondence before reporting
paired rotation curves. Starless gas systems require a separate gas selection.
The three-model galaxy montage still requires evolved, identified counterparts.
