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

## Measurements at redshift 29

[Grammar job 1924623](measured/accounting.psv) completed on 2 January.
At all [19 resolved rings](measured/rings.csv) around five distinct
centres, the median peculiar field points outwards. It offsets 12.7–30.2%
of the inward acceleration from homogeneous deceleration. The sum points
inwards on every ring. The mean proper radial velocity remains outward
and exceeds the Hubble speed by 2.0–4.3%. These measurements describe
expanding gas. They do not establish gravitational binding or predict
the time of turnaround.

At the current peak in tracer-rich gas the three resolved rings give
the following velocities in km s⁻¹. Positive radial velocity denotes
expansion. The mean azimuthal speed lies well below the dispersion.

| Proper radius (kpc) | Mean azimuthal | Azimuthal dispersion | Peculiar radial | Proper radial |
| ---: | ---: | ---: | ---: | ---: |
| 2 | −0.00024 | 0.0495 | 0.099 | 5.016 |
| 4 | −0.00179 | 0.0937 | 0.207 | 10.041 |
| 8 | +0.00142 | 0.1825 | 0.402 | 20.070 |

The [full table](measured/gravity.json) uses positive inward gravity.
In the CSV, median_inward_m_s2 gives the peculiar contribution, bg_si
the homogeneous term and relative_si their sum, all in m s⁻².
The two sites for the intersection coincide and enter the count once.
The [paired analysis](../g451_z29_transfer_1924292/) requires the ΛCDM
output before we can compare the models at this epoch.

Run `python3 -IsB measured/join.py | cmp - measured/rings.csv` to check
the join against the existing velocity profiles. Verify the local files
with `sha256sum --strict -c bundle.sha256 sources.sha256 spool.sha256`.
The original job directory at
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_q29_gravity_1924623`
passed all three checks for artifacts, inputs and parents.
