# First common high-resolution G451 output

Grammar job 1912304 waits for the L13 inputs (1912085) and the
ΛCDM and QUMOND first steps (1912088 and 1912089). It sizes both
integrations to \(z=84.470978\) from the first-step accounting and
the corresponding verified L12 intervals. The wall-time request
includes a 50 per cent allowance above the time projection. The
first-step advance also bounds the planning estimate of the number
of coarse steps. Each integration writes one checkpoint and zero
backups. The size estimate uses the measured G451 L12 checkpoints
and the ratio of the actual L13 to G451 L12 reader inventories.

The controller records the per-rank memory measurement, wall-time
forecast and combined free-space check before it submits either
model. Both children wait for the controller's successful completion.
The resource calculation is an estimate of the cost of the scheduled
output. Actual time and memory depend on how refinement and load
balance evolve.

Grammar job 1912285 recovered MPI elapsed times of 10.907 hours
and 7.563 hours from the archived ΛCDM and QUMOND L12 integrations.
It replayed the storage estimate and exercised the scheduler arguments,
rejection of workloads beyond the resource limits, and duplicate
detection. The L13 first-step records and scheduler responses in
this test were fixtures. The production controller will use the
actual L13 measurements when both input runs complete.
