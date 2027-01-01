# Directional comparison at the two G451 gas peaks

## Measured contrasts at redshift 58.832

[Grammar completed the job](result/slurm.psv) in two seconds on
2 CPUs. At the ΛCDM density peak the signed difference in inward
peculiar acceleration was positive along every sampled direction
at all five resolved radii. At the QUMOND density peak it changed
sign around each circle. The [table of samples](result/angles.csv)
and [summary](result/report.json) use ΛCDM minus QUMOND in m s⁻².

| Radius (proper kpc) | Positive directions at the QUMOND peak (out of 64) | Positive diameters (out of 32) | Distinct pairs of AMR leaves |
|---:|---:|---:|---:|
| 0.5 | 30 | 15 | 30 |
| 1 | 28 | 14 | 54 |
| 2 | 36 | 16 | 64 |
| 4 | 43 | 18 | 64 |
| 8 | 32 | 16 | 64 |

At 8 kpc around the QUMOND peak, 32 directional differences were
positive and 32 negative. Averaging antipodal points gave 16 positive
and 16 negative diameters. This split persists when a uniform reference
acceleration cancels. Subtracting the two separate ring medians gives
+6.18 × 10⁻¹⁵ m s⁻². Taking the median of the paired differences gives
−2.46 × 10⁻¹⁴ m s⁻². The directional values span −6.36 × 10⁻¹² to
+6.78 × 10⁻¹² m s⁻². A single sign for the whole ring therefore
depends on how we summarize it. Changing from the stored to the
refreshed ΛCDM force or from 8 to 32 ranks changes none of the
directional signs on any resolved ring.

Adding the homogeneous background makes the difference positive at
every resolved sample around both peaks. At 8 kpc the difference
between the two background terms alone is +3.35 × 10⁻¹¹ m s⁻².
The two cosmologies also differ in age, matter content and initial
perturbations. The gas has yet to form a rotating stellar system.
These measurements cannot distinguish the two laws of gravity in a
galactic RAR.

## Measurement and registration

The [common-plane result](../g451_same_plane_1921516/) compares the
median force in each model. Around the ΛCDM peak we already know the
ordering at every sampled position. At each resolved radius all 64
ΛCDM projections point inward and all 64 QUMOND projections are
nonpositive. At the QUMOND peak the ΛCDM field has both signs. In
particular, 33 of 64 ΛCDM projections at 8 proper kpc are nonpositive.
Separate ring medians cannot determine which model has the larger
inward component at each position.

[Job 1923232](job.psv) uses the [paired samples](../../tools/g451_azimuth.py)
to compute the signed inward acceleration in ΛCDM minus that in
QUMOND at the same azimuth. The comparison uses each model's force
relative to its central cell. It also averages the two projected
differences at each end of a diameter. A constant reference acceleration
cancels between opposite directions. A spatial gradient can survive.
The output distinguishes the peculiar field from the relative
acceleration including the homogeneous background. Each direction
has equal weight. Adjacent directions can hit the same leaf, so the
counts cannot serve as independent trials.

The [script](../../tools/g451_azimuth.sbatch) reads the compact samples
from the [8- and 32-rank replays](../g451_force_clock_pair_1900233/)
in parallel and checks the cell address at every angle. It reuses
the QUMOND samples from job 1921516. The [synthetic tests](tests.txt)
cover a shifted reference, ties, a difference between the two medians
and the median of paired differences, and swapped cells.

Grammar accepted one job with two CPUs, 2 GiB and five minutes.
The request writes no snapshots or backups. The [submission receipt](registered.sha256)
covers the script at the [specified revision](revision.txt) and the
two small registration files. The job was pending at admission.
We verified the completion marker
`G451_AZIMUTH_VERIFIED`, the Slurm exit status and the checksum
manifests in `/gpfs/kjhan/RAR_QUMOND/analysis/g451_azimuth_1923232`.
