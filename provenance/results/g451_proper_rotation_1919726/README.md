# Gas rotation over proper radii in G451 at redshift 39

At a proper separation R, radial gas motion relative to the centre
includes the local peculiar radial velocity and H(a) R. The two G451
backgrounds have different expansion rates at the same redshift.
The [analysis](../../tools/g451_rotation_extent.py) checks the rate
in each spherical profile against that model's output header, verifies
the step and scale factor, and shifts the mean radial velocity. It
preserves the radial variance when it recalculates the rms speed.
The peculiar mean and rms remain available in the output.

At each radius the absolute mean azimuthal velocity must exceed both
the proper radial rms speed and the azimuthal velocity dispersion.
The radius must span at least two local cell widths and no azimuth may
sample the central cell. Adjacent radii with a common direction of
rotation form an interval. We intersect the qualifying pairs of radii
in the two tagged frames. The gas in each model defines its own axis.
The last qualifying point bounds the sampled extent of streaming.
These measurements alone cannot establish a disc in equilibrium.

[Grammar job 1919726](registration.json) follows the existing pair
analysis 1914530. Its archived code uses peculiar velocities for the
original rotation table. Use the new job's `rotation.json` for the
proper radial comparison when it completes. The job reads the compact
tables and text headers, creates no snapshots and leaves both writers
and the continuation to redshift 29 unchanged. The first L13 status
report already applies this correction to the original profiles.
The code now also applies it when generating new first-output reports.

The scheduler accepted the request for one CPU and 1 GiB for up to
five minutes. We compared both spooled scripts with their source
revisions. Nine small tests of the velocity and header checks and ten
tests of the L13 analysis and reporting passed. The new job was waiting
for the pair at registration. No measured rotation interval at redshift
39 follows from these tests.
