# From IC 5152 force contrasts to simulated H I centroids

The [earlier 168 arcsec force contrast](../ic5152_wide_1760074/README.md) retained its sign under the two catalogue centres. The 184 arcsec contrast changed sign. Neither passed the baryonic acceleration cut at both centres. Both remain exploratory. We kept the observed velocities closed and used the same two triples without moving the apertures.

## Physical and numerical assumptions

The [calculation](../../tools/icgas.py) recomputes the 16 kpc, 256³ periodic reference fields at the two fixed sky origins. Both radial fields must reproduce the saved 132 samples. A spherical NFW halo inferred from stellar mass contributes to the equilibrium and the response in the Newtonian calculation. We use the QUMOND potential of the baryons alone for the other field.

An [isothermal gas annulus](../../tools/rar_annulus.py) evolves in the prescribed potential. Its initial equilibrium uses the azimuthal mean radial force and the logarithmic slope of the H I profile smoothed at 24 arcsec. The pressure term uses an 8 km/s sound speed. The radial domain extends from 32 to 336 arcsec. A five Myr ramp introduces the nonaxisymmetric radial and tangential forcing. The damping rate is one half the local circular frequency of the equilibrium flow. The response does not feed back into the gravitational field. The pattern is observed at a fixed orientation at each age, so these are response histories at a common viewing phase.

Use modes 1 through 4 for the signal and modes 2 and 4 alone as a symmetry control. The native experiments use 4 arcsec spacing, 128 angles, closed boundaries, a pattern speed of 10 km/s/kpc and stellar M/L of 0.5 or 0.7. For M/L 0.5 at both centres, vary one setting at a time with a 2 arcsec, 256 angle grid, reservoir boundaries or pattern speeds 0 and 20 km/s/kpc. These are sensitivity cases with common data.

## Projection and checks

Project radial and tangential speeds at inclination 46 degrees. For the intrinsic case sample the six rings directly. For mock centroids divide the beam integral of evolved surface density times line-of-sight speed by the beam integral of surface density. Weight polar cells by radius and use the measured LVHIS Gaussian restoring beam (46.65 × 39.57 arcsec, position angle 7.77 degrees) truncated at five standard deviations. This synthetic tracer uses the azimuthal average of an already beam-smoothed map for initialization. Its detailed observed morphology is unconstrained. The calculation omits instrumental noise, channel fitting and emission outside the simulated annulus.

Add the signed projected speeds on each pair of opposite rays. Measure the middle value minus a linear interpolation in log radius between the endpoints, then average over the eleven angles. A constant systemic velocity drops out. The sign is tied to a positive rotational projection along the selected major axis. A sign of an acceleration contrast need not transfer to this statistic in km/s.

The first attempt (1760133) failed its symmetry check because it used 64-direction indices on the finer polar grid. Revision 64a249b2 maps the angles by the grid ratio and verifies both Cartesian positions. It tests a constant radial and azimuthal velocity field, then requires every opposite-ray contrast of the even-mode controls to vanish to 10⁻⁹ km/s with and without the beam. Each integration checks mass and angular momentum including exchanges and torque, with residuals below 10⁻¹¹. Only corrected runs enter the comparison.

## Matched and unmatched predictions

[Grammar 1760152](icgas_report_1760152/summary.csv) compares two different quantities. The paired gap subtracts the NFW prediction from the QUMOND prediction at the same origin, mass normalization, gas settings, age and resolution. The interval margin measures separation when each model may use any settings at a fixed age. A negative margin means that the scalar intervals overlap.

| Response age (Myr) | 168 arcsec paired gap (km/s) | 168 arcsec interval margin (km/s) | 184 arcsec positive gaps out of 12 |
|---:|---:|---:|---:|
| 10 | 0.032 to 0.069 | 0.016 | 12 |
| 20 | 0.090 to 0.263 | −0.002 | 12 |
| 30 | 0.119 to 0.500 | −0.168 | 12 |
| 40 | 0.133 to 0.645 | −0.331 | 11 |
| 50 | 0.130 to 0.581 | −0.364 | 10 |
| 60 | 0.108 to 0.372 | −0.322 | 9 |

All 72 matched 168 arcsec gaps are positive with the LVHIS beam. At 10 and 20 Myr the intrinsic statistic has one negative gap at each time. The consistent projected ordering is therefore conditional on the observing operator. The 72 comparisons share data and simulations. Their count cannot be used as independent evidence. The 184 arcsec paired gap spans −0.042 to +0.486 km/s by 60 Myr. The contrast is a signed combination of multiple centroids.

## Two-dimensional comparison

[Grammar 1760165](icpair_1760165/joint.csv) uses the two projected bends together. Each coordinate has units of km/s. The distance between the convex hulls gives the largest gap between the families along any unit linear combination. The [algorithm](../../tools/icpair.py) checks whether the convex hull of pairwise differences contains zero and verifies the closest separating direction when it does not. These distances describe the finite model library without statistical error weights. The hulls include mixtures which need not represent realizable galaxies.

At 60 Myr the hulls for both centres together intersect. Fixing the LVHIS or S4G centre gives distances 0.0986 and 0.1224 km/s, respectively. At fixed ages from 10 to 50 Myr the two-centre distances are only 0.0088–0.0156 km/s. Pooling all ages gives zero hull distance even within either centre. In the table, myr = 0 denotes this pooled comparison. The closest two simulated points are 0.00240 km/s apart in the LVHIS-centred pool, compared with a minimum 0.03594 km/s at matched settings. No single affine combination of these two scores separates the pooled families. Nonlinear scores and other observables remain untested here.

[Figure PDF](icpair_1760165/bends.pdf) · [Simulated points](icpair_1760165/points.csv) · [All matched contrasts](icgas_report_1760152/gaps.csv)

![Beam-weighted bends at 60 Myr and across all ages](icpair_1760165/bends.png)

The shaded polygons enclose the model points. They do not define confidence regions. The ages refer to time since forcing began. The nominal spherical halo describes a restricted control. An independent constraint on gas response history, asymmetric halo tests and a prospective target passing the baryonic match are needed before opening velocities for a gravity comparison.

## Reproduction

Each directory contains the source revision and batch script. Verify the local files with sha256sum -c artifacts.sha256 within each directory. Parent manifests reference the original cluster files. For icgas.sbatch append the revision, case index (0 and 1 for LVHIS and S4G at M/L 0.5, 2 and 3 at 0.7), spacing, pattern speed and reservoir flag. The first line of response.csv after the header records the settings. The summary uses runs 1760140 through 1760151 in order.
