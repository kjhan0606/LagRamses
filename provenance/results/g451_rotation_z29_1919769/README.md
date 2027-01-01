# Gas rotation at redshift 29 in the original G451 pair

Grammar [job 1919769](status.txt) waits for controller 1914530.
The controller selects the original L12 zooms. The level-12 control
derived from the level-13 fields and the high-resolution production
runs follow a separate schedule.

After the controller registers the continuations, the [observer](../../tools/g451_z29_rotation.py)
checks the identities of the two parents at redshift 39 and the
requested expansion factor of both children. The job IDs and command
for the paired measurement must agree with the registration log.
The observer can follow either the previously submitted QUMOND writer
or a replacement chosen by the controller. A directory for each pair
prevents duplicate submission. The observer launches no hydro jobs.

The [measurement](../../tools/g451_rotation_extent.py) waits for the
paired analysis at redshift 29. It checks the Hubble rate against
each output header. The proper radial mean includes H(a) R and the
radial variance is unchanged. Adjacent resolved rings must rotate in
the same direction within a model. The mean azimuthal speed must
exceed both the proper radial rms speed and the azimuthal dispersion.
The resulting interval measures gas streaming around the tagged
density peak. A stellar rotation curve requires a separate stellar
association. The archived controller and its stellar analysis still
use their original velocity conventions.

The [regression tests](tests.txt) exercised the dispatcher from
`8764a176dc621ac37f10b2e28d8b329feb454d72` with simulated scheduler
calls. The tests covered both QUMOND paths, mismatched jobs, incorrect
epochs, duplicate entries, gas rotation and cosmology headers.
We compared both the parent and observer scripts stored by Slurm
with the corresponding Git revisions. The [scheduler checks](preflight.json)
cover one CPU and 1 GiB for up to five minutes per job. Both jobs
write compact records with no new snapshots or backups. The measured
profile and the final analysis job ID await the parent jobs.
