# Triaxial orientation and centre offsets in the fixed NGC 2403 annuli

Grammar 1764679 retains the 0.50 kpc uniform-volume windows and uses
the antisymmetric vertical force across the disc plane. It evaluates
the exact confocal acceleration of an individual uniform ellipsoid,
rotated and translated with respect to the disc. The code reproduces
the tilted oblate result in its axisymmetric limit.

The finite grid contains 2100 ellipsoids in each of nine offset
cases. The longest semiaxis ranges from 0.25 to 12 kpc. The shortest
axis is at least 0.681632 of the longest. Tilts are 0, 30, 60, and
90 degrees. Angles of rotation about the shortest axis before
tilting are 0, 45, and 90 degrees. Centre offsets range up to 1 kpc
parallel and perpendicular to the disc. We reevaluate the strongest
coarse candidates with up to 24 nodes in radius and height and
96 azimuths.

The largest ratio of outer to inner normalized restoring acceleration
is 1.06909 for an oblate component displaced vertically by 1 kpc.
Increasing quadrature resolution changes the ratio from 1.06896.
The aligned centred ordering can therefore fail under displacement.
The minimum uniform-volume QUMOND prediction is 1.23564. Every
sampled case gives positive annular restoring accelerations.
The scan reports the largest sampled ratios. Continuous orientation,
offset, and shape ranges are not exhausted. No observed velocities
or vertical forces enter the comparison.
