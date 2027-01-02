# How the choice of centre affects the G451 QUMOND field

In the [original measurements](../g451_q29_kinematics_1924009/measured/kinematics.json)
the maximum density in tracer-rich gas moved to a position 18.18 proper
kpc from the previous comoving position, using the scale factor at
redshift 29. At a radius of 8 proper kpc the two choices of centre give
opposite trends in the magnitude of the peculiar gravitational field.

| Redshift | Centre | Median inward peculiar acceleration (10⁻¹³ m s⁻²) | Mean outward peculiar speed (km s⁻¹) |
| ---: | --- | ---: | ---: |
| 39 | Tracer peak at redshift 39 | −1.431 | 0.316 |
| 29 | Same comoving position | −2.301 | 0.840 |
| 29 | Tracer peak at redshift 29 | −1.045 | 0.402 |

The outward component grows at the original position and falls when
we select the density peak again. The measured radial speed increases
in both comparisons. The gas angular momentum inside 2 proper kpc defines
a new plane at each position and epoch. Each difference can therefore
include changes in orientation. The peaks need not trace the same gas.

## Relative gravity and expansion

The [ring measurement](../../tools/rar_zoom_ring_forces.py) subtracts
the central acceleration before projecting the field inwards. A uniform
acceleration cancels. The homogeneous deceleration across a proper radius
R contributes an additional −(ä/a)R to the inward component. This term
is constant around a ring, so we can add it directly to the median.
The resulting quantity describes the gravitational contribution to the
relative acceleration. Pressure forces can also change the gas velocity.
An inward gravitational contribution can coexist with outward motion.

For each resolved radius, the [analysis](../../tools/g451_q29_gravity.py)
reports the signed acceleration in SI units and in units of H²R. It
first measures the change at the old comoving position and then the
change upon selecting the peak again at redshift 29. We also measure
the angle between the planes. Only radii resolved in all three profiles
enter the differences. We count coincident centres once when summarizing
redshift 29. The [redshift 39 reference](../g451_background_acceleration_20270101/relative_gravity.json)
provides a check at all four resolved radii around the tracer peak.

The [five tests](unit.txt) use synthetic data. The [job](job.txt)
requests one CPU and 2 GiB for up to five minutes. It reads only small
tables and two snapshot headers, with no new snapshots or backups.
The [script](../../tools/g451_q29_gravity.sbatch) matched the Slurm copy.
The [initial status](initial.json) records the queue after submission.

At [10:56 KST on 2 January 2027](queue.json) the analysis was waiting
for priority. The table above comes directly from the earlier profiles.
Results including the homogeneous term at redshift 29 are pending.
The last [paired measurement](../g451_pair_update_1923299/) is at
redshift 39. The [controller](../g451_z29_transfer_1924292/) still
requires the ΛCDM output from 1923828. The two common L12 controls
1914121 and 1914122 are separate integrations.

Check the registration with `sha256sum --strict -c bundle.sha256 sources.sha256 spool.sha256`.
The expected location on Grammar is
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_q29_gravity_1924623`.
Check COMPLETE, the job exit code and all three manifests there before
using gravity.json.
