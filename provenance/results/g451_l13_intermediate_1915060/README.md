# G451 L13 split of the redshift-71 to redshift-49 interval when required

The verified ΛCDM first step gives an 18.14-hour estimate for the
first common epoch, at a = 0.011699877790578905. The archived L12
ΛCDM MPI times were 39,264 seconds for that interval (1801900) and
40,207 seconds for the following interval (1802556). Using their
ratio gives a provisional L13 estimate of 18.57 hours to continue
to a = 0.01387312356273937. The measured L13 interval will replace
that estimate when those two snapshots have been saved.

Extrapolating that rate in log(a) gives 39.91 hours for ΛCDM to
reach the redshift-49 reference from that point. The existing
50 percent wall-time allowance rounds the request to 60 hours,
above the 46-hour limit. The same scaling gives requests of
31 and 30 hours if the run stops first at the archived common
a = 0.016713407728917315. Grammar verified that scale factor in
both L12 checkpoints (ΛCDM 1804770, step 572 and QUMOND 1804769,
step 480). These figures are a planning sensitivity check based
on ΛCDM. The scheduler's decision uses the verified L13 evolution
rate and memory measurement for each model.

The direct redshift-49 plan runs when both models pass. If only
the measured wall-time or step limits prevent that plan, the
controller tests the two smaller intervals. It submits one
additional common restart output only when both intervals are
projected to fit and the paired disk budget passes. It then
uses the measured rates from the midpoint to size the final job
toward redshift 49. The redshift-39 continuation and the paired
stellar and gas analysis read the verified native output number
from the recorded ancestry.

A 13-case Python suite passed. A scheduler fixture passed both
the direct and the split routes through redshift 39, including
the shifted HDF5 file numbers and the two analysis dependencies.
Registration job 1915060 on Grammar now points to revision
5b61a664839a9d0c9912ec6dcc0bf81b712d2178 and waits for 1914870.
The earlier pending registration 1914971 was replaced. At
registration, the QUMOND first-step job 1914869 remained queued.
