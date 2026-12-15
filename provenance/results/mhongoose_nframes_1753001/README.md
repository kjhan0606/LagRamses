# Free acceleration of the reference frame in NGC 5068

Grammar 1753001 completed on grammar110 in 13 s at revision
[4a2ebda](https://github.com/kjhan0606/LagRamses/tree/4a2ebda6f9ab0cbbb9a9d6fb6f4c439311f57aa3).
The inputs consist of the [archived force samples](../mhongoose_nfield_1752801/README.md).
The job used no observed velocities. No new gravitational solves,
snapshots or backups were required.

## Question and checks

The [two specified frames](../mhongoose_npool_1752849/README.md)
both enter the original conservative test. We next asked whether a
different uniform frame acceleration could match the baryon forces
at fixed positions. We ran the [angular and Cartesian tests](../mhongoose_vectors_1752239/README.md)
for all nine triplets, six choices of orientation and centre, and
two grids, with any positive constant stellar M/L shared by both
H I maps. Each of the 108 cases uses both maps. The grid spacings
are 250 pc for mesh 256 and 125 pc for mesh 512.

The first relaxation permits a separate acceleration shift at every
angle in each map. Each shift has to apply to all three radii.
A physical uniform acceleration in the disc plane has just two
components. We tested every angular survivor with a Cartesian
vector per map and then a single vector common to both maps.
The common vector refers to the original, unsubtracted frame.
The component fields reproduce the combined acceleration. Switching
between the archived starting frames leaves the angular bounds
within 1e-7 dex and preserves the decisions with one vector per map.
A common vector in the original frame need not be common after
subtraction of different central accelerations in the two maps.

## Results

No triplet passes 0.03 dex even in the angular relaxation. Five
cases pass the relaxed test at 0.05 dex. Four fail when a Cartesian
vector is required for each map. In particular, no triplet works
at the photometric centre in either plane on either mesh.

Only the inner plane about the published ring centre on the 250 pc
mesh admits a common Cartesian vector at 0.05 dex. The triplet
covers 56, 88 and 120 arcsec. One feasible example has M/L 0.938675
and acceleration components (−6.5277e−12, 1.0814e−11) m s⁻²
in the disc coordinate convention. Substitution of the unrounded
values recovers 0.0500 dex. The example establishes feasibility
only and gives no estimate of the true stellar mass or acceleration.
The triplet intersects the excluded sector. At 125 pc even the
angular relaxation requires at least 0.05324 dex.

Only the outer orientation about the ring centre retains all
nine triplets under both conventions for the excluded sky sector.
The lowest angular bounds there are 0.06089 and 0.05930 dex
on the coarse and fine grids. No choice gives a uniform solution
on both meshes at 0.05 dex. The calculation tests a change of
reference frame at fixed positions. The external field effect in
QUMOND and the true warp require separate models.

See the [summary](products/summary.csv) and [individual cases](products/triplets.csv).
The angular count includes every survivor of the relaxation.
The uniform count allows one vector per map and the common count
requires a shared vector. The clear flag reports the independent
sector cut. A blank angular bound indicates that even the relaxed
conditions fail at the limiting tolerance.
