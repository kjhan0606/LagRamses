# Where the circular projection fails

[Review and method](../../rar_recovery_review_20261215.md). Grammar
1752644 reuses the [archived Newtonian and QUMOND accelerations](../mhongoose_odd_1752289/README.md).
The test compares the sign of the inward radial force at a ray with
the H I weight from emitters having nonpositive inward force. Each
sector has 11 rays at angles from −28.125 to +28.125 degrees about
the positive or negative projected major axis. Positive refers to
the adopted position angle. The calculation uses no observed velocity
or new choice of rotation sense.

The [sector table](products/sectors.csv) summarizes 88 samples per
entry, from 11 angles, two maps, two mass normalizations, and two
force meshes. A count with suffix all requires the same angle to
fail for all eight input choices. The suffix any requires a failure
in at least one choice. Light fractions refer to the restored positive
tracer and the additional Gaussian beam. Only beams with support
can be interpreted. For the empirical relation the sign belongs to
the input Newtonian baryon field. The [full table](products/angles.csv.gz)
retains the signed accelerations, angular positions, and coverage.
The checks reproduce the original masks of all nine triplets for both
projection methods before any common H I selection. Missing circular
solutions do not constitute a measurement of outward acceleration.

## Results

The 7 s run on grammar007 covers 54,912 individual samples. At the
published ring centre after subtracting the acceleration at the
origin, the following examples have complete paired tracer coverage.
The entries count rays satisfying the condition under all eight
combinations of radio map, stellar mass normalization, and force grid.

| Galaxy | Side | Radius (arcsec) | QUMOND inward force ≤ 0 | More than half of the beam weight from such emitters |
| --- | --- | ---: | ---: | ---: |
| NGC 7424 | Negative | 88 | 3/11 | 3/11 |
| NGC 7424 | Negative | 104 | 3/11 | 3/11 |
| NGC 7424 | Negative | 120 | 3/11 | 3/11 |
| ESO 300-G014 | Positive | 24 | 4/11 | 4/11 |
| ESO 300-G014 | Positive | 40 | 3/11 | 3/11 |
| ESO 300-G014 | Positive | 56 | 3/11 | 3/11 |

For example, at 104 arcsec in NGC 7424 the three negative values
on the r00_t00 map with stellar M/L 0.5 and 125 pc cells occur at
196.875, 202.5, and 208.125 degrees in the disc. The corresponding
beam fractions are 0.654, 0.895, and 0.984. At 8 arcsec both sides
have entirely positive ray samples despite contributions from
invalid emitters at every beam position. Weak beam contributions
therefore explain only part of the loss. The original selection
and the condition on the infrared centre remain unchanged.
No result ranks the gravity models using observed gas kinematics.
