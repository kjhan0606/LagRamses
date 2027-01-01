# Distinguishing gas circulation from apparent rotation in Group 451

[Grammar](registration.psv) accepted two read-only analyses on 2 January
2027. Neither analysis had run at registration. Each requests two CPUs
and 8 GiB for up to 30 minutes. No snapshots or backups are scheduled.

| Job | Input | Report required | ΛCDM writer | QUMOND writer |
| --- | --- | --- | --- | --- |
| 1922197 | First common level-13 output at redshift 84.47 | 1915482 | 1915476 | 1915477 |
| 1922198 | Original level-12 pair at redshift 39 | 1914530 | 1913267 | 1910324 |

The two epochs use different initial hierarchies. Each row compares
cosmologies at fixed epoch. A difference between rows cannot isolate
mass resolution or time evolution. The [paired launch](../../tools/g451_circulation.sbatch)
requires explicit writer IDs and checks the report revision, model
order, epoch, and file digests. At redshift 39 the analysis also
requires LLF transport with the sonic slope limiter in both input
decks and both policies. The earlier script named ΛCDM job 1804895
by default. The [thermal audit](../g451_z39_q_diagnosis_1913386/)
excludes the earlier ΛCDM run. No redshift-39 result from the old
circulation script enters the comparison.

## Measurements

The [analysis](../../tools/g451_circulation.py) first reproduces the
density-weighted velocity from 64 directions at each sampled radius.
We then split each ring at the grid planes and integrate the
piecewise constant Cartesian gas velocity over every arc. The ratio
of the circulation to the circumference equals the signed mean
azimuthal speed with uniform angular weight. The proper radial rms
includes H(z)R once. The two measures can differ when dense gas
samples only a part of the velocity field.

At the maximum of the tagged gas density, the report gives the
following sets of adjacent radii in proper kpc.

* The density-weighted statistic uses the original angular samples.
* The circulation statistic uses the full arcs, including the largest
  cell and any intersections with the central cell. Each statistic
  requires a radius of at least two cell widths, no central-cell hits,
  and an absolute mean azimuthal speed above both the rms proper
  radial speed and the azimuthal dispersion. Adjacent samples must
  have the same sign.
* `same_sense_pairs_kpc` requires agreement of the two signs within
  each model at both endpoints. The two gas axes are independent.
* `planar_sign_stable_pairs_kpc` also requires the absolute circulation
  speed to exceed the amplitude of the two planar terms varying as
  twice the viewing azimuth. See the [arc integral](../g451_circulation_1895561/).
  The condition tests the sign of the first cosine coefficient for
  planar flow with uniform angular weights. Vertical velocities,
  emission weights and finite beam size can change the observed sign.

`summary.json` gives the common pairs for both models. A missing spin
produces a null comparison. An empty list means no measured interval
passes the stated criteria. Even a passing interval requires independent
evidence for a stellar disc and radial force balance before an RAR
interpretation.

## Verification

The [20 tests](tests.log) include synthetic AMR snapshots for both
gravity laws, pure shear with nonuniform gas density, radial expansion,
counter-rotation and mismatched epochs. [Nine staging cases](staging.log)
verify input selection and preservation with disposable fixtures.
The [Slurm scripts](submission.txt) matched the committed file in
both registrations. The registration and tests give no evidence
for or against a formed galaxy.
