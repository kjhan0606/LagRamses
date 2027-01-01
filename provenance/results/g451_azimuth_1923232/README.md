# Directional comparison at the two G451 gas peaks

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
Use the output only after checking the completion marker
`G451_AZIMUTH_VERIFIED`, the Slurm exit status and the checksum
manifests in `/gpfs/kjhan/RAR_QUMOND/analysis/g451_azimuth_1923232`.
