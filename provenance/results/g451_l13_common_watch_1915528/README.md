# Notification for the first matched G451 L13 output

Grammar job 1915528 waits for the two first-output jobs 1915476
and 1915477 and their joint report 1915482 to reach terminal states.
It uses revision `8c113fa71963d14de0f0aed7382751522748cbd6`.
After a successful joint analysis it verifies the report manifest
and the identities of both snapshots. The status includes the
stellar census over each box and within the stated local aperture,
gas streaming at the tagged density peak, and the measured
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

An isolated replay assessed report identity, checksum rejection,
a cancelled analysis, and both old and new status publication. It
repeated a valid report without producing a second commit. The
simulated records stayed in the test repository. The live
publication job awaits the real common snapshots and their analysis.
