# How much does projection change a radial contrast in the RAR?

In four of the five FIRE-2 hosts with resolved rotation throughout the
selected radial range, the rms error in the projected contrast at 60°
exceeds the size of a previously calculated change in the QUMOND force.
In m11b the ordering reverses at 45° and 60° and changes back at 75°.
The force change uses the same baryonic distribution in each host at
two imposed field strengths. FIRE-2 supplies the actual gas velocities.
No gas was evolved in the imposed QUMOND field.

[Viewing errors and coverage](../iv_projection_plot_1895500/viewing.pdf) ·
[Quality counts](../iv_projection_plot_1895500/quality.csv) ·
[Per host](summary.csv) · [Per direction](views.csv) ·
[Earlier measurements](../iv_check_1894502/README.md)

## Measured contrasts at 60° inclination

D is the outer minus inner mean log residual relative to the empirical
RAR. Each projection uses the same median baryonic force as the
intrinsic calculation. This holds the RAR reference fixed while
changing how we estimate the azimuthal speed. We compare the rms of
D from projected rotation minus D from the intrinsic gas rotation with
the magnitude of the mean change in D from the QUMOND field. The
force calculation averaged six directions and raised the external
Newtonian acceleration from 0.003 to 0.03 a₀.

| Host | Usable views | RMS error (dex) | Absolute field change (dex) | Views with larger absolute error | Random axis rms (km/s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| m11b | 36 | 0.0402 | 0.0482 | 9 | 0.93 |
| m11c | 36 | 0.2074 | 0.0621 | 29 | 7.02 |
| m11d | 34 | 0.1536 | 0.0136 | 31 | 6.41 |
| m11h | 11 | 0.1955 | 0.0007 | 11 | 14.49 |
| m11v | 36 | 0.1197 | 0.0215 | 32 | 7.37 |

For m11h averaging the force over azimuth instead of taking its median
changes even the sign of the six-direction average. Only eleven views
allow a fit at all radii in that host. Counts use the same gas repeatedly
and carry no interpretation as independent galaxy counts.

## Geometry and selection

Grammar 1895474 projects the neutral mass weighted velocity of gas
inside 20 kpc in each of eight stored FIRE-2 hosts. The disc normal is
the neutral gas angular momentum direction within 10 kpc. The intrinsic
reference uses gas within 1 kpc of the plane. We check its rotation
against the original 14 rings at radii 7.25 to 13.75 kpc. Hosts m11e,
m11i and m11q fail the original sample size or rotation requirement
in one or more rings. They remain in the tables without a bias estimate.

For 36 azimuths at each of three inclinations we project both positions
and velocities, then infer radii assuming a thin disc with known geometry.
The sky test includes gas off the plane and uses a single disc orientation.
The planar control uses the true radii and in-plane velocities of the thin
selection. The height control adds vertical velocities to that selection.
The difference between the sky and height cases includes changes in
sample membership as well as projection. It cannot isolate thickness alone.

Each ring fit includes a constant and sine and cosine terms through order
three. The circular speed is the first cosine coefficient after division by
sin i. Each ring must have a positive fitted speed, at least 100 effective
samples and a weighted design matrix condition number no larger than 10.
The last threshold is a diagnostic choice. A single missing ring excludes
the view. The rms includes bias and scatter. It does not include beam
smearing, noise or uncertainty about centres and orientations.

The last column measures the rms component of the second harmonic
along a uniformly random reference axis. For each view we first average
the coefficient vectors across eight outer rings. The second moment
averaged over axes is half the squared length of that vector.
The diagnostic characterizes intrinsic gas motions with no alignment
assumed between those motions and an external field. The galaxies and
radii differ from the [DDO 154 experiment](../iv_project_1895452/README.md).
It would be inappropriate to use this number as the observational error
on that model or to infer a sample size by combining the two experiments.
