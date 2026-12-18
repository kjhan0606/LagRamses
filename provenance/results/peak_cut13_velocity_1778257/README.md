# Differential velocity response across two zoom resolutions

Grammar 1778257 subtracts the Newtonian gas velocity from the QUMOND
velocity at each Eulerian position. For L14 we first take a volume
average over each octet of velocities. This measures a spatially averaged
velocity rather than the velocity obtained by dividing total momentum by
total mass. We take increments of the difference field at the [same
positions and separations](../peak_cut13_compare_1778168/).

The relative rms difference between the L13 and restricted L14 velocity
increments stays below 0.032% in both cubes. Subtracting the mean
increment along each axis raises this fraction to 0.133–0.136% in
the smaller cube and 0.204–0.207% in the larger cube.

The response13 and response14 entries compare velocity increments with
the corresponding final differential acceleration times eight steps
of 0.0425 in code units. This converts to m/s with the snapshot units.
In these entries coarse_rms labels the measured velocity response and
fine_rms labels the proxy at the same resolution. The relative rms
mismatch stays below 1.01% after mean subtraction. The proxy omits force
evolution, transport and pressure differences. This check measures the
early gas response and does not constrain circular speeds in discs.
