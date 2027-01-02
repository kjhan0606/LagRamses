# Relative gravity in the two G451 zooms

The radial peculiar accelerations have opposite signs around the ΛCDM
gas peak at redshifts 48.98 and 39. Does this imply that relative gravity
acts outward in the QUMOND zoom? The [measurements](gravity.json) show
that the homogeneous deceleration exceeds the outward contribution at
both epochs. Once we include it, the median radial gravitational
acceleration points inward in both models around either peak, in every
sampled plane at all three radii.

We use the [stored ring medians](../g451_plane_scan_1924027/measured/)
after subtracting the acceleration at the centre. For a proper separation
R the inward component is g_rel = g_pec − (ä/a)R. The added term has no
azimuthal dependence. We calculate it from each snapshot's own matter,
curvature and Λ background and use that model's H for the normalization.
The input fields describe two different cosmological histories. At fixed
redshift the elapsed times since initialization differ as well.

The table gives the range of g_rel/(H²R) across 576 planes around the
ΛCDM peak, using 128 azimuths per ring. We use the same location, plane
and proper radius in both fields.

| Redshift | R (proper kpc) | ΛCDM | QUMOND |
| --- | ---: | ---: | ---: |
| 48.98 | 8  | 0.594–0.704 | 0.460–0.496 |
| 48.98 | 12 | 0.531–0.650 | 0.460–0.496 |
| 48.98 | 16 | 0.518–0.629 | 0.460–0.496 |
| 39 | 8  | 0.675–0.843 | 0.423–0.495 |
| 39 | 12 | 0.600–0.734 | 0.423–0.495 |
| 39 | 16 | 0.543–0.683 | 0.423–0.495 |

The choice of centre changes the comparison. At the ΛCDM peak,
ΛCDM gives the larger normalized inward acceleration at all three radii
in every plane. At the QUMOND peak the same ordering holds over only
5.6 and 17.9 per cent of the hemisphere, respectively. The reverse
ordering holds over 35.2 and 56.8 per cent. The remaining planes do
not have one strict ordering across all three radii. In physical units
ΛCDM gives the larger inward median in every case. Its homogeneous
term alone is about 6.4 times that in the baryon-only background.
Differences between these runs cannot isolate the gravity law.

The two peaks are maxima in gas with a tracer fraction above one half,
including the buffer. They lie 43.32 and 46.15 proper kpc apart.
The ΛCDM writer saves the peculiar field before the next Poisson solve.
The angular test checks sampling on the stored mesh and leaves force
accuracy and mesh convergence open. It concerns ring medians, so
individual directions can differ. Pressure and centrifugal terms do
not enter this diagnostic. At [redshift 39](../g451_pair_update_1923299/)
the mean proper radial velocities at 8 proper kpc are still positive
and neither zoom has formed stars. These measurements cannot yet
establish a circular speed or a radial acceleration relation.

## Checks and reproduction

Grammar job 1924131 completed in three seconds on two CPUs and wrote
no snapshots. All three available [native spin checks](../g451_background_acceleration_20270101/)
at 8 kpc passed. Every plane passed the parent mesh coverage test.
The 144-plane grid and both interleaved 64-azimuth samples confirm the
inward signs. In the JSON, l and q refer to ΛCDM and QUMOND. The field
`full` gives the quadrature weight of planes that pass a condition at
all three radii. The field `stable` additionally requires both subsets
to pass. Each denominator is the full hemisphere. The two spin axes
have zero weight. The samples describe a single zoom region.

Run `bash restore.sh /path/to/new-directory` in this checkout to recover
the exact inputs from the [pinned revision](revision.txt) and verify
their hashes. The [parent manifest](parents.sha256) records the original
GPFS paths. In the restored directory on allocated Grammar CPUs, run
`python -sB g451_plane_gravity.py >replay.json` with NumPy and SciPy
and compare with `gravity.json`. The [batch script](job.sbatch) records
the checks against the original files.
