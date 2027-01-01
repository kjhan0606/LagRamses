# First common output for Groups 470 and 434

The archived first hydro steps confirm the two initial conditions
for each group. Group 470 is the next candidate for an independent
galaxy comparison. Its selection uses NGC 1744 photometry and its
first QUMOND update uses 52.8 million leaf cells. Group 434 uses the
NGC 2403 selection and 75.6 million leaf cells. Both pairs use their
own common white-noise fields and the transfer functions for each
cosmology.

The four prepared decks use the scale factor measured in the
verified Group 451 L12 output, \(a=0.011699877790578905\).
Each deck schedules one HDF5 output at \(z=84.47097824\).
The backups and periodic dumps are disabled by the recorded step
intervals. The jobs request 8 tasks with 32 GiB per task in ΛCDM
and 16 with 20 GiB per task in QUMOND. The shared scheduler can
place the tasks across nodes. The estimated pair output is
28.33 GiB for Group 470 and 40.40 GiB for Group 434.

The preflight uses the sealed reader and first-step manifests. It
checks that each initial field exists and that the archived runtime
matches the planned runtime. At launch the runner also verifies the
field hashes. Grammar accepted all four requests in test-only mode.
The requests specified the first Group 451 L13 writers as
prerequisites. [Preflight parameters](cases.psv) ·
[Scheduler responses](scheduler-preflight.txt).

The collisionless parent predicts 4.86 to 4.88 million equivalent
L12 CDM particle masses inside \(R_{200{\rm c}}\) for Group 470.
The corresponding estimate inside 9.02 proper kpc is
0.102 to 0.115 million. The evolved ΛCDM run must measure the actual
particle census and contamination. The evolved QUMOND run requires
a separate inventory of stars and gas cells. The remaining groups
1059, 487, and 503 still require completed initial-condition runs
and reader checks.

The preflight uses source revision
`2b03f51ff3bd4ef6e496d80e4e895225d297f8a4`. The archived snapshots
and initial trace counts are in the
[parent aperture archive](../zoom_apertures_1804240/) and the
[disc aperture archive](../zoom_disc_radii_1804507/).
