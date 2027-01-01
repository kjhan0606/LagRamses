# The uniform exterior field in the G451 periodic force calculation

Grammar job 1918345 reads the verified QUMOND output at redshift 39
and keeps the two density peaks, ring axes, source masks, and
256³ and 512³ parent meshes of the [original comparison](../g451_z39_parent_rings_1917781/).
For each interior source the new calculation evaluates the field
twice. We first solve without an imposed field. We then add the
exterior Newtonian acceleration at the peak as a constant vector
in the QUMOND source. Both solves use the same interior density,
cosmological normalization, and discrete face flux.
[QUMOND field equation](https://arxiv.org/abs/0911.5464).

The difference between the two interior solves gives the response
to a uniform external field. The exact nonadditive term equals the
full periodic acceleration minus the two separate interior and
exterior accelerations. We form both terms at each azimuth after
subtracting the acceleration at the peak. The reported residual
subtracts the uniform response from the exact term before computing
ring medians and RMS values. The table also records the largest
variation of the exterior Newtonian field around each ring.

Seven regression tests passed. The synthetic tests check Newtonian
invariance, the zero-field limit, a nonzero QUMOND response, and the
signed decomposition on two mesh sizes. The production comparison
uses the saved gas before stellar birth.

At 14:08 KST on 1 January 2027 the replacement was registered, with
two CPUs, 32 GiB, a 30 minute limit, and the original priority offset.
Slurm cancelled the previous pending job 1917781. The batch currently
awaits priority and writes compact results without snapshots or
backups. [Scheduler and handoff records](replacement.json).
