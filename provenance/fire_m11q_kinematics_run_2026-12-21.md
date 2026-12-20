# FIRE-2 m11q native kinematics run record

The [comparison criteria](fire_m11q_kinematics_plan_2026-12-21.md) are
fixed at f569746d. This test uses external snapshots and does not write
RAMSES outputs. No observed velocity field is used.

* Grammar 1797183 reads the four public m11q chunks with the source
  URLs, object tags, sizes and mass counts from 1795685. It checks
  cumulative counts and masses for each species in the 20 kpc aperture
  at 10 pc spacing. This job requests 2 CPUs, 16 GiB and 75 minutes.
  Only the aperture, provenance and logs are saved. The source data
  remain on the public server.
* [Grammar 1797200](results/rar_p2_fireqfield_1797200/summary.json)
  ran 97b301c6 on m11b. It checked gas and both circular speed predictions
  for twenty rings, eight views, two beams and three force grids against
  the [earlier calculation](results/rar_fire_matched_1797114/rings.csv)
  with an absolute tolerance of 10⁻⁷ km/s. The classifications and ring
  masks agreed. Nineteen radii passed the numerical and sampling cuts.
  Eight pairs qualified. For both beams all three outer pairs showed
  opposite signs in total gravity and QUMOND in every view. This
  reproduces an existing noiseless result in one galaxy.
* Grammar 1797205 uses the same code after successful completion of
  1797183. The runner verifies inputs, checksums, the analysis plan,
  the exact extraction revision and the m11b regression. Both gravity
  jobs request 4 CPUs and 32 GiB for up to 25 minutes. For m11q inspect
  the summary, individual differences, regularity, grid stability and
  rejected pairs under the Grammar analysis directory
  `/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_fireqfield_1797205`.
  An accepted submission or the m11b regression does not establish
  an m11q result.
