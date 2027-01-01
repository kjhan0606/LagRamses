# Notification for the first matched G451 L13 output

Grammar job 1917769 waits for the two first-output jobs 1915476
and 1915477 and their joint report 1915482 to reach terminal states.
It uses revision `c40be0dd2461ca4f3215a38387bd2417200f2203`.
The previous publisher, 1915528, was cancelled after Grammar
accepted and released its replacement on 1 January 2027 at 12:39:51 KST.
[Scheduler receipt](proper-velocity-slurm.psv).
After a successful joint analysis it verifies the report manifest
and the identities of both snapshots. The status includes the
stellar census over each box and within the stated local aperture,
gas streaming in proper coordinates at the tagged density peak, and the measured
four- and twelve-step predictions to redshifts 49 and 39. The job
publishes the accounting state if an integration or the joint
analysis ends unsuccessfully.

The existing hourly G451 monitor reads
[l13-common-status.json](https://raw.githubusercontent.com/kjhan0606/LagRamses/codex/g451-first-output/l13-common-status.json)
and matches the three job IDs before delivering a notice. The
one-step notification and the lower resolution record have their own
files. The status job reads compact metadata and writes zero
simulation snapshots or backups. It uses one task, two CPUs,
1 GiB and a five-minute limit.

An isolated replay of the original publisher assessed report identity,
checksum rejection, and a cancelled analysis. A repeated valid report
produced a single commit in the test repository.

The publisher adds the snapshot's expansion speed at each sampled
radius to the mean radial peculiar velocity. It combines this corrected
mean with the radial variance to form the proper radial RMS. The
azimuthal streaming criterion then uses the proper radial RMS and the
azimuthal dispersion. The checkpoint header supplies the background
parameters for each model. Its checksum is verified through the
joint report's parent manifest.

In the archived redshift-84.47 pair, the proper mean radial velocity
at 1 kpc was outward at 26.23 km/s in ΛCDM and 11.82 km/s in QUMOND.
Both models had azimuthal speeds below 0.004 km/s there. The tagged
peak in each model had zero resolved rotation-dominated intervals
at the sampled radii. [Archived paired ring measurements](../g451_l13_report_replay_1914634/).

The replacement passed the Grammar Python regression suite with tests
for expanding gas, conservation of radial variance under the velocity
shift, and a corrupted checkpoint header. The archived snapshot
measurements are from L12. The live publisher awaits the L13 pair.
